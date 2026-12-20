#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex cplx;
static long N, L;
static cplx *tw, *zb;
static unsigned char *dirty;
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
static void energy(const double *g, long double *num, long double *den)
{
    for (long i = 0; i < L; i++) zb[i] = i < N ? g[i] + I * g[i] * g[i] : 0;
    fft(zb, 0);
    for (long k = 0; k <= L / 2; k++) {
        long m = (L - k) % L;
        cplx Zk = zb[k], Zm = zb[m];
        cplx Gk = (Zk + conj(Zm)) / 2, Hk = (Zk - conj(Zm)) / (2 * I);
        double a = creal(Gk * conj(Gk)), b = creal(Hk * conj(Hk));
        zb[k] = a + I * b; zb[m] = a + I * b;
    }
    fft(zb, 1);
    for (int b = 0; b < 8; b++) { num[b] = 0; den[b] = 0; }
    for (long j = 1; j < N; j++) {
        double r = creal(zb[j]) / L, d = cimag(zb[j]) / L;
        int bb = (int)(32.0 * j / N); if (bb > 31) bb = 31;
        int band = bb < 4 ? 0 : bb < 9 ? 1 : bb < 16 ? 2 : 3;
        num[band] += (long double)r * r; den[band] += d;
        if (dirty && !dirty[j]) { num[4 + band] += (long double)r * r; den[4 + band] += d; }
    }
}
static unsigned long long rng = 88172645463325252ULL;
static unsigned long long xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static void out(const char *tag, long id, long double *num, long double *den)
{
    long double tn = 0, td = 0;
    for (int b = 0; b < 4; b++) { tn += num[b]; td += den[b]; }
    long double cn = 0, cd = 0;
    for (int b = 4; b < 8; b++) { cn += num[b]; cd += den[b]; }
    printf("%s %ld %.10Lf %.10Lf %.10Lf %.10Lf %.10Lf %.6Le %.6Le", tag, id, tn / td, num[0] / den[0], num[1] / den[1], num[2] / den[2], num[3] / den[3], tn, td);
    if (cd > 0) printf(" %.10Lf %.10Lf %.10Lf %.10Lf %.10Lf %.6Le", cn / cd, num[4] / den[4], num[5] / den[5], num[6] / den[6], num[7] / den[7], cd);
    printf("\n");
}
int main(int argc, char **argv)
{
    if (argc < 5) { fprintf(stderr, "usage: coin36 x c nperm seed   (c = 0: gate mode, lambda on all n)\n"); return 1; }
    long X = atol(argv[1]); double c = atof(argv[2]); long nperm = atol(argv[3]);
    rng ^= strtoull(argv[4], 0, 10) * 0x9E3779B97F4A7C15ULL; for (int i = 0; i < 16; i++) xr();
    long double num[8], den[8];
    if (c == 0) {
        N = X; L = 2 * N;
        tw = malloc(L / 2 * sizeof(cplx)); zb = malloc(L * sizeof(cplx));
        for (long k = 0; k < L / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)L);
        signed char *lam = malloc(X + 1); int *rem = malloc((X + 1) * sizeof(int));
        for (long n = 0; n <= X; n++) { lam[n] = 1; rem[n] = (int)n; }
        for (long p = 2; p <= X; p++) {
            if (rem[p] != p) continue;
            for (long n = p; n <= X; n += p) { int e = 0; while (rem[n] % p == 0) { rem[n] /= p; e++; } if (e & 1) lam[n] = -lam[n]; }
        }
        double *g = malloc(N * sizeof(double));
        for (long n = 1; n <= X; n++) g[n - 1] = lam[n];
        energy(g, num, den);
        out("LAM", X, num, den);
        return 0;
    }
    N = X / 2; L = 2 * N;
    tw = malloc(L / 2 * sizeof(cplx)); zb = malloc(L * sizeof(cplx));
    for (long k = 0; k < L / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)L);
    double zc = pow((double)X, c);
    int *spf = calloc(N, sizeof(int));
    for (long p = 3; p * p <= X; p += 2) {
        if (spf[p >> 1]) continue;
        for (long q = p * p; q <= X; q += 2 * p) if (!spf[q >> 1]) spf[q >> 1] = (int)p;
    }
    int ridx[30]; { int r30[8] = {1, 7, 11, 13, 17, 19, 23, 29}; for (int i = 0; i < 30; i++) ridx[i] = -1; for (int i = 0; i < 8; i++) ridx[r30[i]] = i; }
    long nr = 0, npm = 0;
    long *site = malloc(N * sizeof(long)); int *cell = malloc(N * sizeof(int)); unsigned char *lab = malloc(N);
    int maxcell = 0;
    for (long k = 1; k < N; k++) {
        long n = 2 * k + 1;
        int pr = spf[k] == 0;
        double lp = pr ? (double)n : (double)spf[k];
        if (lp <= zc) continue;
        if (ridx[n % 30] < 0) continue;
        int b = (int)floor(4.0 * log2((double)X / n));
        site[nr] = k; cell[nr] = b * 8 + ridx[n % 30]; lab[nr] = pr; if (cell[nr] > maxcell) maxcell = cell[nr];
        nr++; npm += pr;
    }
    dirty = calloc(N, 1);
    for (long k = 1; k < N; k++) {
        long p = 2 * k + 1;
        if (spf[k] || (double)p <= zc || (double)p > (double)X / zc) continue;
        for (long h = 2 * p; h < X; h += 2 * p) dirty[h / 2] = 1;
    }
    int nc = maxcell + 1;
    long *cnt = calloc(nc + 1, sizeof(long)), *cp = calloc(nc, sizeof(long));
    for (long i = 0; i < nr; i++) { cnt[cell[i] + 1]++; cp[cell[i]] += lab[i]; }
    for (int q = 0; q < nc; q++) cnt[q + 1] += cnt[q];
    long *ord = malloc(nr * sizeof(long)), *pos = calloc(nc, sizeof(long));
    for (long i = 0; i < nr; i++) ord[cnt[cell[i]] + pos[cell[i]]++] = i;
    double *rho = malloc(nc * sizeof(double)); int used = 0;
    for (int q = 0; q < nc; q++) { long m = cnt[q + 1] - cnt[q]; rho[q] = m ? (double)cp[q] / m : 0; used += m > 0; }
    double *g = calloc(N, sizeof(double));
    for (long i = 0; i < nr; i++) g[site[i]] = lab[i] - rho[cell[i]];
    energy(g, num, den);
    printf("INFO x %ld c %.2f z %.2f nrough %ld nprime %ld cells %d\n", X, c, zc, nr, npm, used);
    out("TRUE", 0, num, den);
    unsigned char *pl = malloc(nr);
    for (long t = 1; t <= nperm; t++) {
        memcpy(pl, lab, nr);
        for (int q = 0; q < nc; q++) {
            long a = cnt[q], m = cnt[q + 1] - cnt[q];
            for (long i = m - 1; i > 0; i--) {
                long j = (long)(xr() % (unsigned long long)(i + 1));
                long ia = ord[a + i], ja = ord[a + j];
                unsigned char tt = pl[ia]; pl[ia] = pl[ja]; pl[ja] = tt;
            }
        }
        for (long i = 0; i < nr; i++) g[site[i]] = pl[i] - rho[cell[i]];
        energy(g, num, den);
        out("PERM", t, num, den);
        fflush(stdout);
    }
    return 0;
}
