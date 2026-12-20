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

static void kap(const char *name, signed char *f, cplx *z)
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
        double p0 = cabs(Ek + wk * Ok), p1 = cabs(Ek - wk * Ok);
        p0 *= p0; p1 *= p1;
        s += (long double)p0 * p0 + (long double)p1 * p1;
    }
    s /= L;
    long double D = ((long double)Q * Q - Q) / 2, T = (s - (long double)Q * Q) / 2;
    printf("%s x %ld Q %ld sum %ld kappa %.7Lf z %.3Lf\n", name, X, Q, S, T / D, (T / D - 1) * sqrtl((long double)X));
    fflush(stdout);
}

int main(int argc, char **argv)
{
    long XMAX = atol(argv[1]);
    int nseed = atoi(argv[2]);
    int per = atoi(argv[3]);
    long XMIN = atol(argv[4]);
    signed char *mu = malloc(XMAX + 2), *f = malloc(XMAX + 2), *ep = malloc(XMAX + 2);
    int *rem = malloc((XMAX + 2) * sizeof(int)), *lpf = calloc(XMAX + 2, sizeof(int));
    for (long n = 0; n <= XMAX; n++) { mu[n] = 1; rem[n] = (int)n; }
    mu[0] = 0;
    for (long p = 2; p <= XMAX; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= XMAX; n += p) {
            int e = 0;
            if (!lpf[n]) lpf[n] = (int)p;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            mu[n] = e >= 2 ? 0 : -mu[n];
        }
    }
    free(rem);
    long LM = 1; while (LM < 2 * XMAX + 2) LM <<= 1;
    cplx *z = malloc(LM / 2 * sizeof(cplx));
    for (int sd = 0; sd <= nseed; sd++) {
        if (sd == 0) { for (long n = 0; n <= XMAX; n++) f[n] = mu[n]; }
        else {
            for (long n = 0; n <= XMAX; n++) ep[n] = rbit() ? 1 : -1;
            f[0] = 0; f[1] = 1;
            for (long n = 2; n <= XMAX; n++) { long p = lpf[n]; f[n] = (signed char)(ep[p] * f[n / p]); }
            for (long n = 1; n <= XMAX; n++) f[n] = mu[n] ? f[n] : 0;
        }
        for (double lx = log2((double)XMIN); lx <= log2((double)XMAX) + 1e-9; lx += 1.0 / per) {
            X = (long)llround(pow(2.0, lx));
            L = 1; while (L < 2 * X + 2) L <<= 1;
            M = L / 2;
            tw = malloc(M / 2 * sizeof(cplx));
            for (long k = 0; k < M / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)M);
            char nm[32]; sprintf(nm, "seed%d", sd);
            kap(nm, f, z);
            free(tw);
        }
    }
    return 0;
}
