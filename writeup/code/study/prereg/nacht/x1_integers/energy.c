#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

typedef double complex cplx;

static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;

static void fft(cplx *a, long n, int inv)
{
    for (long i = 1, j = 0; i < n; i++) {
        long bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= n; len <<= 1) {
        long half = len >> 1;
        double ang = (inv ? 2.0 : -2.0) * M_PI / len;
        for (long k = 0; k < half; k++) {
            cplx w = cos(ang * k) + I * sin(ang * k);
            for (long i = k; i < n; i += len) {
                cplx u = a[i], v = a[i + half] * w;
                a[i] = u + v;
                a[i + half] = u - v;
            }
        }
    }
}

static unsigned char *composite;
static long X, HALF;

static double lambda_odd(long k)
{
    long n = 2 * k + 1;
    if (n < 3) return 0.0;
    if (!composite[k]) return log((double)n);
    for (long p = 3; p * p <= n; p += 2) {
        if (composite[p >> 1]) continue;
        if (n % p) continue;
        long m = n;
        while (m % p == 0) m /= p;
        return m == 1 ? log((double)p) : 0.0;
    }
    return 0.0;
}

static double *gvals;

static void load_g(cplx *z, long M)
{
    for (long m = 0; m < M; m++) {
        long a = 2 * m, b = 2 * m + 1;
        double ga = a < HALF ? gvals[a] : 0.0;
        double gb = b < HALF ? gvals[b] : 0.0;
        z[m] = ga + I * gb;
    }
}

static void spectral_square(cplx *z, long M, int conv)
{
    long L = 2 * M;
    for (long k = 0; k <= M / 2; k++) {
        long km = (M - k) % M;
        cplx zk = z[k], zm = z[km];
        double ang = -2.0 * M_PI / L;
        cplx wk = cos(ang * k) + I * sin(ang * k);
        cplx wm = cos(ang * (M - k)) + I * sin(ang * (M - k));
        cplx ye_k = (zk + conj(zm)) / 2, yo_k = (zk - conj(zm)) / (2 * I);
        cplx ye_m = (zm + conj(zk)) / 2, yo_m = (zm - conj(zk)) / (2 * I);
        cplx G[4];
        G[0] = ye_k + wk * yo_k;
        G[1] = ye_k - wk * yo_k;
        G[2] = ye_m + wm * yo_m;
        G[3] = ye_m - wm * yo_m;
        cplx Y[4];
        for (int t = 0; t < 4; t++) Y[t] = conv ? G[t] * G[t] : G[t] * conj(G[t]);
        cplx nk = (Y[0] + Y[1]) / 2 + I * (Y[0] - Y[1]) / (2 * wk);
        cplx nm = (Y[2] + Y[3]) / 2 + I * (Y[2] - Y[3]) / (2 * wm);
        z[k] = nk;
        z[km] = nm;
    }
}

static double get_real(cplx *z, long idx)
{
    long m = idx >> 1;
    return (idx & 1) ? cimag(z[m]) : creal(z[m]);
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: energy x outprefix\n"); return 1; }
    X = atol(argv[1]);
    HALF = X / 2;
    composite = calloc(HALF + 1, 1);
    for (long p = 3; p * p <= X; p += 2) {
        if (composite[p >> 1]) continue;
        for (long q = p * p; q <= X; q += 2 * p) composite[q >> 1] = 1;
    }
    gvals = malloc(HALF * sizeof(double));
    long double sg = 0, sg2 = 0, sg4 = 0;
    long npr = 0;
    for (long k = 0; k < HALF; k++) {
        double v = lambda_odd(k);
        gvals[k] = v;
        sg += v; sg2 += (long double)v * v; sg4 += (long double)v * v * v * v;
        if (v > 0 && !composite[k]) npr++;
    }
    long double diag = (sg2 * sg2 - sg4) / 2;

    double *S = malloc(HALF * sizeof(double));
    for (long j = 0; j < HALF; j++) S[j] = TWO_C2;
    for (long p = 3; p < HALF; p += 2) {
        if (composite[p >> 1]) continue;
        double f = (double)(p - 1) / (double)(p - 2);
        for (long j = p; j < HALF; j += p) S[j] *= f;
    }

    long M = 1;
    while (M < HALF) M <<= 1;
    cplx *z = malloc(M * sizeof(cplx));
    load_g(z, M);
    fft(z, M, 0);
    spectral_square(z, M, 0);
    fft(z, M, 1);
    double L = (double)M;

    int NB = 32;
    long double cE2[4] = {0, 0, 0, 0}, cS2W[4] = {0, 0, 0, 0}, cDg[4] = {0, 0, 0, 0};
    double *Edump = getenv("DUMP") ? malloc(HALF * sizeof(double)) : NULL;
    long double sumR = 0, sumR2 = 0, sumX = 0, sumS2W2 = 0, sumE = 0, sumE2 = 0, sumSW = 0;
    long double binE2[64], binD[64], binS2W2[64];
    memset(binE2, 0, sizeof binE2); memset(binD, 0, sizeof binD); memset(binS2W2, 0, sizeof binS2W2);
    double maxfrac = 0;
    for (long j = 1; j < HALF; j++) {
        double r = get_real(z, j) / L;
        double rr = nearbyint(r * 1e6) / 1e6;
        double h = 2.0 * j;
        double w = (double)X - h;
        double hl = S[j] * w;
        double e = r - hl;
        sumR += r; sumR2 += (long double)r * r;
        sumX += (long double)hl * e;
        sumS2W2 += (long double)hl * hl;
        sumSW += hl;
        sumE += e; sumE2 += (long double)e * e;
        if (getenv("DUMP")) Edump[j] = e;
        int b = (int)(h * NB / X); if (b >= NB) b = NB - 1;
        binE2[b] += (long double)e * e;
        int ci = ((2 * j) % 3 == 0) * 2 + ((2 * j) % 5 == 0);
        cE2[ci] += (long double)e * e;
        cS2W[ci] += (long double)S[j] * S[j] * w;
        binS2W2[b] += (long double)hl * hl;
        (void)rr; (void)maxfrac;
    }
    long double sumRexact = (sg * sg - sg2) / 2;

    float *delta = malloc((HALF + 1) * sizeof(float));
    double acc = 0;
    delta[0] = 0;
    for (long k = 0; k < HALF; k++) { acc += gvals[k] - 2.0; delta[k + 1] = (float)acc; }
    long double sumL1 = 0, sumE1 = 0, sumEres2 = 0, sumXres = 0;
    for (long j = 1; j < HALF; j++) {
        double r = get_real(z, j) / L;
        double h = 2.0 * j, w = (double)X - h;
        double e = r - S[j] * w;
        long a = (long)((X - 2 * j) / 2), bb = (long)(X / 2), c = j;
        double el = S[j] * (delta[a] + delta[bb] - delta[c]);
        sumL1 += (long double)el * el;
        sumE1 += (long double)e * el;
        sumEres2 += (long double)(e - el) * (e - el);
        sumXres += (long double)S[j] * w * (e - el);
    }
    free(delta);

    for (long m = 0; m < M; m++) {
        long a = 2 * m, b = 2 * m + 1;
        double ga = a < HALF ? gvals[a] * gvals[a] : 0.0;
        double gb = b < HALF ? gvals[b] * gvals[b] : 0.0;
        z[m] = ga + I * gb;
    }
    fft(z, M, 0);
    spectral_square(z, M, 0);
    fft(z, M, 1);
    FILE *fd = getenv("DUMP") ? fopen(getenv("DUMP"), "w") : NULL;
    for (long j = 1; j < HALF; j++) {
        double h = 2.0 * j;
        int b = (int)(h * NB / X); if (b >= NB) b = NB - 1;
        binD[b] += get_real(z, j) / L;
        cDg[((2 * j) % 3 == 0) * 2 + ((2 * j) % 5 == 0)] += get_real(z, j) / L;
        if (fd) fprintf(fd, "%ld %.6f\n", j, get_real(z, j) / L);
    }
    if (fd) fclose(fd);
    if (Edump) {
        char fe[600];
        snprintf(fe, sizeof fe, "%s.E", getenv("DUMP"));
        FILE *ff = fopen(fe, "w");
        for (long j = 1; j < HALF; j++) fprintf(ff, "%ld %.6f %.9f\n", j, Edump[j], S[j]);
        fclose(ff);
    }

    load_g(z, M);
    fft(z, M, 0);
    spectral_square(z, M, 1);
    fft(z, M, 1);
    long double n3x2 = 0;
    for (long k = 0; k < HALF; k++) {
        double gk = gvals[k];
        if (gk == 0) continue;
        double c = get_real(z, 2 * k) / L;
        n3x2 += (long double)gk * gk * (c - gk * gk);
    }
    long double q4 = sumR2 - diag - n3x2;

    char fn[512];
    snprintf(fn, sizeof fn, "%s.txt", argv[2]);
    FILE *fo = fopen(fn, "w");
    fprintf(fo, "x %ld\n", X);
    fprintf(fo, "nprimes_odd %ld\n", npr);
    fprintf(fo, "psi_odd %.10Lf\n", sg);
    fprintf(fo, "sumL2 %.10Lf\n", sg2);
    fprintf(fo, "sumL4 %.10Lf\n", sg4);
    fprintf(fo, "diag %.10Le\n", diag);
    fprintf(fo, "sumR %.10Le\n", sumR);
    fprintf(fo, "sumR_exact %.10Le\n", sumRexact);
    fprintf(fo, "sumR2 %.12Le\n", sumR2);
    fprintf(fo, "sumSW %.12Le\n", sumSW);
    fprintf(fo, "sumS2W2 %.12Le\n", sumS2W2);
    fprintf(fo, "sumX %.12Le\n", sumX);
    fprintf(fo, "sumE %.12Le\n", sumE);
    fprintf(fo, "sumE2 %.12Le\n", sumE2);
    fprintf(fo, "n3x2 %.12Le\n", n3x2);
    fprintf(fo, "q4data %.12Le\n", q4);
    fprintf(fo, "kappa %.9Lf\n", sumE2 / diag);
    fprintf(fo, "t3 %.9Lf\n", n3x2 / diag);
    fprintf(fo, "t4data %.9Lf\n", (q4 - sumS2W2) / diag);
    fprintf(fo, "tX %.9Lf\n", sumX / diag);
    fprintf(fo, "lin1 %.9Lf\n", sumL1 / diag);
    fprintf(fo, "crosslin1 %.9Lf\n", 2 * sumE1 / diag);
    fprintf(fo, "kappa_res1 %.9Lf\n", sumEres2 / diag);
    fprintf(fo, "tXres1 %.9Lf\n", sumXres / diag);
    for (int c = 0; c < 4; c++)
        fprintf(fo, "class %d %.12Le %.12Le %.12Le\n", c, cE2[c], cDg[c], cS2W[c]);
    for (int b = 0; b < NB; b++)
        fprintf(fo, "bin %d %.9Le %.9Le %.9Le\n", b, binE2[b], binS2W2[b], binD[b]);
    fclose(fo);
    return 0;
}
