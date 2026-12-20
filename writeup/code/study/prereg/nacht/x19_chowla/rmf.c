#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>

typedef double complex cplx;
static long X, L, M;
static cplx *tw;
static uint64_t rs = 88172645463325252ULL;
static int rbit(void) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; return (rs >> 33) & 1; }

static void fft(cplx *a)
{
    for (long i = 1, j = 0; i < M; i++) {
        long bit = M >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= M; len <<= 1) {
        long half = len >> 1, stride = M / len;
        for (long i = 0; i < M; i += len)
            for (long k = 0; k < half; k++) {
                cplx u = a[i + k], v = a[i + k + half] * tw[k * stride];
                a[i + k] = u + v;
                a[i + k + half] = u - v;
            }
    }
}

static long double i4(signed char *f, cplx *z)
{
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
        double p0 = cabs(Ek + wk * Ok), p1 = cabs(Ek - wk * Ok);
        p0 *= p0; p1 *= p1;
        s += (long double)p0 * p0 + (long double)p1 * p1;
    }
    return s / L;
}

int main(int argc, char **argv)
{
    X = atol(argv[1]);
    int ns = atoi(argv[2]);
    rs += atol(argv[3]);
    L = 1; while (L < 2 * X + 2) L <<= 1;
    M = L / 2;
    signed char *mu = malloc(X + 2), *lam = malloc(X + 2), *f = malloc(X + 2);
    int *rem = malloc((X + 2) * sizeof(int)), *lpf = calloc(X + 2, sizeof(int));
    for (long n = 0; n <= X; n++) { mu[n] = 1; lam[n] = 1; rem[n] = (int)n; }
    mu[0] = lam[0] = 0;
    for (long p = 2; p <= X; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= X; n += p) {
            int e = 0;
            if (!lpf[n]) lpf[n] = (int)p;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            mu[n] = e >= 2 ? 0 : -mu[n];
            if (e & 1) lam[n] = -lam[n];
        }
    }
    tw = malloc(M / 2 * sizeof(cplx));
    for (long k = 0; k < M / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)M);
    cplx *z = malloc(M * sizeof(cplx));
    signed char *eps = malloc(X + 2);
    long Q = 0;
    for (long n = 1; n <= X; n++) Q += mu[n] * mu[n];
    long double Dm = ((long double)Q * Q - Q) / 2, Dl = ((long double)X * X - X) / 2;
    for (int s = 0; s < ns; s++) {
        for (long n = 0; n <= X; n++) eps[n] = rbit() ? 1 : -1;
        f[0] = 0;
        for (long n = 1; n <= X; n++) f[n] = mu[n] ? eps[n] : 0;
        long double kr = ((i4(f, z) - (long double)Q * Q) / 2) / Dm;
        f[1] = 1;
        for (long n = 2; n <= X; n++) { long p = lpf[n]; f[n] = (signed char)(eps[p] * f[n / p]); }
        long double kcm = ((i4(f, z) - (long double)X * X) / 2) / Dl;
        for (long n = 1; n <= X; n++) f[n] = mu[n] ? f[n] : 0;
        long double kmf = ((i4(f, z) - (long double)Q * Q) / 2) / Dm;
        for (long n = 1; n <= X; n++) f[n] = eps[n];
        long double kfull = ((i4(f, z) - (long double)X * X) / 2) / Dl;
        printf("%ld %.7Lf %.7Lf %.7Lf %.7Lf\n", X, kr, kmf, kfull, kcm);
        fflush(stdout);
    }
    return 0;
}
