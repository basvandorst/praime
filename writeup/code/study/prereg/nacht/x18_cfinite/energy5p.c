#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

typedef double complex cplx;

static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;

static long X, N, B, L, NB;
static unsigned char *cbits;
static cplx *tw;
static long npp; static int NOPP = 0;
static long *ppk;
static double *ppv;
static long *sp;
static long nsp;

static int is_comp(long k)
{
    return cbits[k >> 3] >> (k & 7) & 1;
}

static void sieve(void)
{
    cbits = calloc(N / 8 + 2, 1);
    cbits[0] |= 1;
    for (long p = 3; p * p < 2 * N + 1; p += 2) {
        if (is_comp(p >> 1)) continue;
        for (long q = p * p; q < 2 * N + 1; q += 2 * p) cbits[(q >> 1) >> 3] |= 1 << ((q >> 1) & 7);
    }
    long cap = 1 << 16;
    ppk = malloc(cap * sizeof(long));
    ppv = malloc(cap * sizeof(double));
    npp = 0;
    for (long p = 3; p * p < 2 * N + 1; p += 2) {
        if (is_comp(p >> 1)) continue;
        for (long q = p * p; q < 2 * N + 1; q *= p) {
            if (npp == cap) { cap *= 2; ppk = realloc(ppk, cap * sizeof(long)); ppv = realloc(ppv, cap * sizeof(double)); }
            ppk[npp] = q >> 1; ppv[npp] = log((double)p); npp++;
            if (q > (2 * N + 1) / p) break;
        }
    }
    for (long i = 1; i < npp; i++) {
        long k = ppk[i]; double v = ppv[i]; long t = i - 1;
        while (t >= 0 && ppk[t] > k) { ppk[t + 1] = ppk[t]; ppv[t + 1] = ppv[t]; t--; }
        ppk[t + 1] = k; ppv[t + 1] = v;
    }
    long lim = (long)sqrt((double)N) + 2;
    sp = malloc(lim * sizeof(long));
    nsp = 0;
    for (long p = 3; p <= lim; p += 2) if (!is_comp(p >> 1)) sp[nsp++] = p;
}

static void fill(long a, double *buf)
{
    long lo = a * B;
    for (long i = 0; i < B; i++) {
        long k = lo + i;
        buf[i] = (k < N && !is_comp(k)) ? log((double)(2 * k + 1)) : 0.0;
    }
    for (long t = 0; t < npp && !NOPP; t++) {
        long k = ppk[t];
        if (k >= lo && k < lo + B && k < N) buf[k - lo] = ppv[t];
    }
}

static void fft(cplx *a, int inv)
{
    for (long i = 1, j = 0; i < L; i++) {
        long bit = L >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= L; len <<= 1) {
        long half = len >> 1, stride = L / len;
        for (long i = 0; i < L; i += len) {
            for (long k = 0; k < half; k++) {
                cplx w = inv ? conj(tw[k * stride]) : tw[k * stride];
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v;
                a[i + k + half] = u - v;
            }
        }
    }
}

static void spectrum(long a, cplx *F, double *buf)
{
    fill(a, buf);
    for (long i = 0; i < B; i++) F[i] = buf[i];
    for (long i = B; i < L; i++) F[i] = 0;
    fft(F, 0);
}

static void sblock(long lo, double *S, long *rem)
{
    for (long i = 0; i < B; i++) {
        long m = lo + i;
        if (m == 0) { rem[i] = 1; S[i] = 0; continue; }
        while (m % 2 == 0) m /= 2;
        rem[i] = m; S[i] = TWO_C2;
    }
    for (long t = 0; t < nsp; t++) {
        long p = sp[t];
        double f = (double)(p - 1) / (p - 2);
        long start = ((lo + p - 1) / p) * p;
        if (start == 0) start = p;
        for (long j = start; j < lo + B; j += p) {
            long i = j - lo;
            while (rem[i] % p == 0) rem[i] /= p;
            S[i] *= f;
        }
    }
    for (long i = 0; i < B; i++) if (rem[i] > 1) S[i] *= (double)(rem[i] - 1) / (rem[i] - 2);
}

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: energy5 x outprefix log2B\n"); return 1; }
    X = atol(argv[1]);
    NOPP = getenv("NOPP") != NULL;
    N = X / 2;
    B = 1L << atoi(argv[3]);
    L = 2 * B;
    NB = (N + B - 1) / B;
    sieve();
    tw = malloc(L / 2 * sizeof(cplx));
    for (long k = 0; k < L / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)L);
    double *buf = malloc(B * sizeof(double));
    long double sg = 0, sg2 = 0, sg4 = 0;
    long npr = 0;
    for (long a = 0; a < NB; a++) {
        fill(a, buf);
        for (long i = 0; i < B; i++) {
            double v = buf[i];
            sg += v; sg2 += (long double)v * v; sg4 += (long double)v * v * v * v;
            long k = a * B + i;
            if (v > 0 && !is_comp(k)) npr++;
        }
    }
    long double diag = (sg2 * sg2 - sg4) / 2;
    cplx *Fa = malloc(L * sizeof(cplx)), *Fb = malloc(L * sizeof(cplx)), *P = malloc(L * sizeof(cplx));
    double *prev = malloc(B * sizeof(double)), *S = malloc(B * sizeof(double));
    long *rem = malloc(B * sizeof(long));
    long double sumR = 0, sumR2 = 0, sumX = 0, sumS2W2 = 0, sumSW = 0, sumE = 0, sumE2 = 0, sumS2W = 0;
    long double cE2[4] = {0, 0, 0, 0}, binE2[32], binS2W2[32];
    memset(binE2, 0, sizeof binE2); memset(binS2W2, 0, sizeof binS2W2);
    int NBIN = 32;
    for (long t = 0; t <= NB; t++) {
        for (long i = 0; i < L; i++) P[i] = 0;
        for (long a = 0; a + t < NB; a++) {
            spectrum(a, Fa, buf);
            if (t == 0) { for (long i = 0; i < L; i++) P[i] += conj(Fa[i]) * Fa[i]; continue; }
            spectrum(a + t, Fb, buf);
            for (long i = 0; i < L; i++) P[i] += conj(Fa[i]) * Fb[i];
        }
        if (t < NB) fft(P, 1);
        if (t > 0) {
            long tb = t - 1, lo = tb * B;
            sblock(lo, S, rem);
            for (long m = 0; m < B; m++) {
                long j = lo + m;
                if (j < 1 || j >= N) continue;
                double r = prev[m] + (t < NB ? creal(P[m + B]) / L : 0.0);
                double h = 2.0 * j, w = (double)X - h, hl = S[m] * w, e = r - hl;
                sumR += r; sumR2 += (long double)r * r;
                sumX += (long double)hl * e;
                sumS2W2 += (long double)hl * hl;
                sumSW += hl;
                sumS2W += (long double)S[m] * S[m] * w;
                sumE += e; sumE2 += (long double)e * e;
                int bb = (int)(h * NBIN / X); if (bb >= NBIN) bb = NBIN - 1;
                binE2[bb] += (long double)e * e;
                binS2W2[bb] += (long double)hl * hl;
                cE2[((2 * j) % 3 == 0) * 2 + ((2 * j) % 5 == 0)] += (long double)e * e;
            }
        }
        if (t < NB) for (long m = 0; m < B; m++) prev[m] = creal(P[m]) / L;
        fprintf(stderr, "lag block %ld/%ld\n", t, NB);
    }
    long double sumRexact = (sg * sg - sg2) / 2;
    char fn[512];
    snprintf(fn, sizeof fn, "%s.txt", argv[2]);
    FILE *fo = fopen(fn, "w");
    fprintf(fo, "x %ld\nblock %ld\n", X, B);
    fprintf(fo, "nprimes_odd %ld\n", npr);
    fprintf(fo, "psi_odd %.10Lf\n", sg);
    fprintf(fo, "sumL2 %.10Lf\n", sg2);
    fprintf(fo, "sumL4 %.10Lf\n", sg4);
    fprintf(fo, "diag %.10Le\n", diag);
    fprintf(fo, "sumR %.10Le\n", sumR);
    fprintf(fo, "sumR_exact %.10Le\n", sumRexact);
    fprintf(fo, "sumR_relerr %.3Le\n", sumR / sumRexact - 1);
    fprintf(fo, "sumR2 %.12Le\n", sumR2);
    fprintf(fo, "sumSW %.12Le\n", sumSW);
    fprintf(fo, "sumS2W %.12Le\n", sumS2W);
    fprintf(fo, "sumS2W2 %.12Le\n", sumS2W2);
    fprintf(fo, "sumX %.12Le\n", sumX);
    fprintf(fo, "sumE %.12Le\n", sumE);
    fprintf(fo, "sumE2 %.12Le\n", sumE2);
    fprintf(fo, "kappa %.9Lf\n", sumE2 / diag);
    fprintf(fo, "tX %.9Lf\n", sumX / diag);
    for (int c = 0; c < 4; c++) fprintf(fo, "classE2 %d %.12Le\n", c, cE2[c]);
    for (int b = 0; b < NBIN; b++) fprintf(fo, "bin %d %.9Le %.9Le\n", b, binE2[b], binS2W2[b]);
    fclose(fo);
    return 0;
}
