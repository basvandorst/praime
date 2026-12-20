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

static void kapw(const char *name, signed char *f, double *w, cplx *z)
{
    long double Q = 0, Q4 = 0, S = 0;
    for (long n = 1; n <= X; n++) { double v = f[n] * w[n]; Q += v * v; Q4 += v * v * v * v; S += v; }
    for (long j = 0; j < M; j++) {
        long a = 2 * j, b = 2 * j + 1;
        z[j] = (a <= X ? f[a] * w[a] : 0) + I * (b <= X ? f[b] * w[b] : 0);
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
    s /= L;
    long double D = (Q * Q - Q4) / 2, T = (s - Q * Q) / 2;
    printf("%s x %ld Q %.1Lf sum %.1Lf kappa %.7Lf z %.3Lf\n", name, X, Q, S, T / D, (T / D - 1) * sqrtl((long double)X));
    fflush(stdout);
}

int main(int argc, char **argv)
{
    X = atol(argv[1]);
    int nr = atoi(argv[2]);
    L = 1; while (L < 2 * X + 2) L <<= 1;
    M = L / 2;
    signed char *mu = malloc(X + 2), *lam = malloc(X + 2), *f = malloc(X + 2), *ep = malloc(X + 2);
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
    double *w = malloc((X + 2) * sizeof(double));
    for (int wt = 0; wt < 3; wt++) {
        for (long n = 0; n <= X; n++) {
            double t = (double)n / X;
            w[n] = wt == 0 ? 1.0 : wt == 1 ? sin(M_PI * t) : (t > 0 && t < 1 ? exp(-1.0 / (t * (1 - t))) * 54.6 : 0);
        }
        char nm[64];
        sprintf(nm, "mu_w%d", wt); kapw(nm, mu, w, z);
        sprintf(nm, "lam_w%d", wt); kapw(nm, lam, w, z);
        for (int r = 0; r < nr; r++) {
            for (long n = 0; n <= X; n++) ep[n] = rbit() ? 1 : -1;
            f[0] = 0; f[1] = 1;
            for (long n = 2; n <= X; n++) { long p = lpf[n]; f[n] = (signed char)(ep[p] * f[n / p]); }
            for (long n = 1; n <= X; n++) f[n] = mu[n] ? f[n] : 0;
            sprintf(nm, "rmf_w%d", wt); kapw(nm, f, w, z);
        }
    }
    return 0;
}
