#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>

typedef double complex cplx;
static long X, L, M;

static void fft(cplx *a)
{
    for (long i = 1, j = 0; i < M; i++) {
        long bit = M >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= M; len <<= 1) {
        long half = len >> 1;
        for (long k = 0; k < half; k++) {
            cplx w = cexp(-2.0 * M_PI * I * (double)k / (double)len);
            for (long i = 0; i < M; i += len) {
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v;
                a[i + k + half] = u - v;
            }
        }
    }
}

static void kap(FILE *fo, const char *name, signed char *f, cplx *z)
{
    long Q = 0, S = 0;
    for (long n = 1; n <= X; n++) { Q += f[n] * f[n]; S += f[n]; }
    for (long j = 0; j < M; j++) {
        long a = 2 * j, b = 2 * j + 1;
        z[j] = (a <= X ? f[a] : 0) + I * (b <= X ? f[b] : 0);
    }
    fft(z);
    long double s = 0;
    for (long k = 0; k < M; k++) {
        long kk = (M - k) % M;
        cplx Ek = (z[k] + conj(z[kk])) / 2, Ok = (z[k] - conj(z[kk])) / (2 * I);
        cplx wk = cexp(-2.0 * M_PI * I * (double)k / (double)L);
        cplx a0 = Ek + wk * Ok, a1 = Ek - wk * Ok;
        double p0 = creal(a0) * creal(a0) + cimag(a0) * cimag(a0), p1 = creal(a1) * creal(a1) + cimag(a1) * cimag(a1);
        s += (long double)p0 * p0 + (long double)p1 * p1;
    }
    s /= L;
    long double D = ((long double)Q * Q - Q) / 2, T = (s - (long double)Q * Q) / 2;
    fprintf(fo, "%s x %ld Q %ld sum %ld T %.3Lf D %.0Lf kappa %.9Lf z %.4Lf\n", name, X, Q, S, T, D, T / D, (T / D - 1) * sqrtl((long double)X));
    fflush(fo);
}

int main(int argc, char **argv)
{
    X = atol(argv[1]);
    L = 1; while (L < 2 * X) L <<= 1;
    M = L / 2;
    signed char *mu = malloc(X + 2), *lam = malloc(X + 2);
    uint32_t *rem = malloc((X + 2) * sizeof(uint32_t));
    for (long n = 0; n <= X; n++) { mu[n] = 1; lam[n] = 1; rem[n] = (uint32_t)n; }
    mu[0] = lam[0] = 0;
    for (long p = 2; p <= X; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= X; n += p) {
            int e = 0;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            mu[n] = e >= 2 ? 0 : -mu[n];
            if (e & 1) lam[n] = -lam[n];
        }
    }
    free(rem);
    signed char *f = malloc(X + 2);
    cplx *z = malloc(M * sizeof(cplx));
    if (!z) { fprintf(stderr, "alloc fail\n"); return 1; }
    FILE *fo = fopen(argv[2], "w");
    kap(fo, "mu", mu, z);
    kap(fo, "lam", lam, z);
    for (long n = 0; n <= X; n++) f[n] = (n & 1) ? mu[n] : 0;
    kap(fo, "mu_odd", f, z);
    for (long n = 0; n <= X; n++) f[n] = (n & 1) ? lam[n] : 0;
    kap(fo, "lam_odd", f, z);
    fclose(fo);
    return 0;
}
