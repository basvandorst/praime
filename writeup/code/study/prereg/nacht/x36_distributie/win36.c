#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex cplx;
static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;
static long X, N, L;
static cplx *tw;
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
        for (long i = 0; i < L; i += len)
            for (long k = 0; k < half; k++) {
                cplx w = inv ? conj(tw[k * stride]) : tw[k * stride];
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v; a[i + k + half] = u - v;
            }
    }
}
static unsigned long long rs;
static unsigned long long sm64(void)
{
    unsigned long long z = (rs += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static long double e1_tail(long double z)
{
    return expl(-z) / z * (1 - 1 / z + 2 / (z * z) - 6 / (z * z * z) + 24 / (z * z * z * z));
}
static int cellof(long j)
{
    int bb = (int)(2.0 * j * 32 / X); if (bb > 31) bb = 31;
    int band = bb < 4 ? 0 : bb < 9 ? 1 : bb < 16 ? 2 : 3;
    return band * 2 + (j % 3 == 0);
}
int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: win36 x k0 k1  (env W, RS=\"z seed\", NOALIGN)\n"); return 1; }
    X = atol(argv[1]); N = X / 2; L = 2 * N;
    long k0 = atol(argv[2]), k1 = atol(argv[3]);
    long W = getenv("W") ? atol(getenv("W")) : 2310;
    long ZT = 0; unsigned long long seed = 0;
    if (getenv("RS")) { char *e = getenv("RS"); ZT = strtol(e, &e, 10); seed = strtoull(e, 0, 10); }
    long PM = N + 2;
    char *cmp = calloc(PM + 1, 1);
    long *pr = malloc((PM / 2 + 8) * sizeof(long)); long np = 0;
    for (long p = 3; p <= PM; p += 2) { if (cmp[p]) continue; pr[np++] = p; for (long q = p * p; q <= PM; q += 2 * p) cmp[q] = 1; }
    double *S = malloc(N * sizeof(double));
    double two = TWO_C2, WZ = 2;
    if (ZT) { long double t2 = 2, wz = 2; for (long t = 0; t < np && pr[t] <= ZT; t++) { long p = pr[t]; t2 *= (long double)p * (p - 2) / ((long double)(p - 1) * (p - 1)); wz *= (long double)p / (p - 1); } two = (double)t2; WZ = (double)wz; }
    for (long j = 0; j < N; j++) S[j] = two;
    for (long t = 0; t < np; t++) { long p = pr[t]; if (p >= N) break; if (ZT && p > ZT) break; double f = (double)(p - 1) / (p - 2); for (long j = p; j < N; j += p) S[j] *= f; }
    long wp[16]; int nw = 0; double dens = 2;
    for (long t = 0; t < np && pr[t] <= W; t++) if (W % pr[t] == 0) { wp[nw++] = pr[t]; dens *= (double)pr[t] / (pr[t] - 1); }
    unsigned char *rsv = 0; long wb[16];
    for (int i = 0; i < nw; i++) wb[i] = (wp[i] - 1) / 2;
    if (ZT) {
        rsv = calloc(N, 1);
        rs = seed * 0x2545F4914F6CDD1DULL + 12345;
        for (int i = 0; i < 8; i++) sm64();
        for (long t = 0; t < np && pr[t] <= ZT; t++) {
            long p = pr[t], b = (long)(sm64() % (unsigned long long)p);
            for (int i = 0; i < nw; i++) if (wp[i] == p) wb[i] = b;
            for (long k = b; k < N; k += p) rsv[k] = 1;
        }
    }
    double *g = malloc(N * sizeof(double));
    for (long k = 0; k < N; k++) { int ok = 1; for (int i = 0; i < nw; i++) if (k % wp[i] == wb[i]) { ok = 0; break; } g[k] = ok ? dens : 0.0; }
    static double *A[8];
    for (int c = 0; c < 8; c++) A[c] = calloc(N, sizeof(double));
    int *cj = malloc(N * sizeof(int));
    for (long j = 1; j < N; j++) cj[j] = cellof(j);
    if (!ZT && !getenv("NOA")) {
        for (long k = 0; k < N; k++) {
            double a[8] = {0, 0, 0, 0, 0, 0, 0, 0};
            for (long j = 1; j < N; j++) {
                double F = (k + j < N ? g[k + j] : 0.0) + (k - j >= 0 ? g[k - j] : 0.0);
                a[cj[j]] += F * F;
            }
            for (int c = 0; c < 8; c++) A[c][k] = a[c];
        }
    }
    long N2 = X / 2 + 1; long double l3 = 0;
    for (long t = 0; t < np && pr[t] <= N2; t++) { long p = pr[t]; if (p < 5) continue; long double u = 1.0L / p; l3 += logl(1 - 3 * u) - 3 * logl(1 - u); }
    { long double P = N2, z = logl(P); l3 += -3 * e1_tail(z) - 8.0L / (2 * P * P * z); }
    double C3p = (double)expl(l3);
    double *s3 = malloc(N * sizeof(double));
    for (long j = 0; j < N; j++) s3[j] = 9.0 * C3p;
    for (long t = 0; t < np; t++) { long p = pr[t]; if (p < 5) continue; if (p >= N) break; double f3 = (double)(p - 1) / (p - 3); for (long j = p; j < N; j += p) s3[j] *= f3; }
    tw = malloc(L / 2 * sizeof(cplx));
    for (long k = 0; k < L / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)L);
    cplx *Ff = malloc(L * sizeof(cplx)), *Fg = malloc(L * sizeof(cplx)), *F2 = malloc(L * sizeof(cplx)), *T = malloc(L * sizeof(cplx));
    double *Rgg = malloc(N * sizeof(double)), *f = malloc(N * sizeof(double));
    for (long i = 0; i < L; i++) Fg[i] = i < N ? g[i] : 0;
    fft(Fg, 0);
    for (long i = 0; i < L; i++) T[i] = conj(Fg[i]) * Fg[i];
    fft(T, 1);
    for (long j = 0; j < N; j++) Rgg[j] = creal(T[j]) / L;
    long double s2w[8] = {0};
    for (long j = 1; j < N; j++) s2w[cj[j]] += (long double)S[j] * S[j] * (double)(X - 2 * j);
    printf("H x %ld W %ld dens %.10f C3p %.15f", X, W, dens, C3p);
    for (int c = 0; c < 8; c++) printf(" %.12Le", s2w[c]);
    printf("\n");
    long BM = 70000;
    char *bc = calloc(BM + 1, 1); long *bp = malloc(BM * sizeof(long)); long nbp = 0;
    for (long p = 3; p <= BM; p += 2) { if (bc[p]) continue; bp[nbp++] = p; for (long q = p * p; q <= BM; q += 2 * p) bc[q] = 1; }
    unsigned char *sv = malloc(N);
    for (long kk = k0; kk <= k1; kk++) {
        long y = kk * X;
        if (!getenv("NOALIGN")) y = W * ((y + W / 2) / W);
        if (getenv("YABS")) y = atol(getenv("YABS"));
        if (ZT) { for (long k = 0; k < N; k++) f[k] = rsv[k] ? 0.0 : WZ; }
        else {
            memset(sv, 0, N);
            if (y == 0) sv[0] = 1;
            for (long t = 0; t < nbp; t++) {
                long p = bp[t]; if (p * p > y + X) break;
                long st = ((y + p) / p) * p; if (st < p * p) st = p * p;
                if (st % 2 == 0) st += p;
                for (long q = st; q <= y + X; q += 2 * p) sv[(q - y - 1) / 2] = 1;
            }
            for (long k = 0; k < N; k++) f[k] = sv[k] ? 0.0 : log((double)(y + 2 * k + 1));
            for (long t = 0; t < nbp; t++) {
                long p = bp[t]; if (p * p > y + X) break;
                for (long q = p * p; q <= y + X; q *= p) { if (q > y) f[(q - y - 1) / 2] = log((double)p); if (q > (y + X) / p) break; }
            }
        }
        long double psi = 0, sf2 = 0, sf4 = 0; long npr = 0;
        for (long k = 0; k < N; k++) { double v = f[k]; psi += v; sf2 += (long double)v * v; sf4 += (long double)v * v * v * v; if (v > 0) npr++; }
        for (long i = 0; i < L; i++) { Ff[i] = i < N ? f[i] : 0; F2[i] = i < N ? f[i] * f[i] : 0; }
        fft(Ff, 0); fft(F2, 0);
        for (long i = 0; i < L; i++) { T[i] = conj(Ff[i]) * Fg[i]; F2[i] = conj(F2[i]) * F2[i]; Ff[i] = conj(Ff[i]) * Ff[i]; }
        fft(T, 1); fft(F2, 1); fft(Ff, 1);
        long double cE2[8] = {0}, cL2[8] = {0}, cLE[8] = {0}, cQ2[8] = {0}, cD[8] = {0}, cH[8] = {0}, cN3[8] = {0};
        for (long j = 1; j < N; j++) {
            double r = creal(Ff[j]) / L, e = r - S[j] * (double)(X - 2 * j);
            double l = (creal(T[j]) + creal(T[L - j])) / L - 2 * Rgg[j];
            int c = cj[j];
            cE2[c] += (long double)e * e; cL2[c] += (long double)l * l; cLE[c] += (long double)l * e; cQ2[c] += (long double)(e - l) * (e - l);
            cD[c] += creal(F2[j]) / L;
            long h = 2 * j;
            if (j <= X / 2 - 1 && h % 3 == 0 && X - 2 * h >= 1)
                cN3[c] += 2 * (long double)s3[j] * (lgammal((long double)(y + X - h + 1)) - lgammal((long double)(y + h + 1)));
        }
        for (long k = 0; k < N; k++) {
            if (g[k] == 0) continue;
            double v = g[k] * log((double)(y + 2 * k + 1)) - g[k] * g[k];
            for (int c = 0; c < 8; c++) cH[c] += (long double)A[c][k] * v;
        }
        printf("G %ld %ld %.10Lf %.10Lf %.10Lf %ld\n", kk, y, psi, sf2, sf4, npr);
        for (int c = 0; c < 8; c++) printf("C %ld %ld %d %.12Le %.12Le %.12Le %.12Le %.12Le %.12Le %.12Le\n", kk, y, c, cE2[c], cL2[c], cLE[c], cQ2[c], cD[c], cH[c], cN3[c]);
        fflush(stdout);
    }
    return 0;
}
