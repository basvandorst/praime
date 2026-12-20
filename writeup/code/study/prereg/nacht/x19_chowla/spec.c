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
    long Q = 0;
    for (long n = 1; n <= X; n++) Q += f[n] * f[n];
    for (long j = 0; j < M; j++) {
        long a = 2 * j, b = 2 * j + 1;
        z[j] = (a <= X ? f[a] : 0) + I * (b <= X ? f[b] : 0);
    }
    fft(z);
    long Q0 = (long)sqrt((double)X);
    long double bins[20][24];
    memset(bins, 0, sizeof bins);
    long double tot = 0;
    long double D = ((long double)Q * Q - Q) / 2;
    for (long k = 0; k < M; k++) {
        long kk = (M - k) % M;
        cplx Ek = (z[k] + conj(z[kk])) / 2, Ok = (z[k] - conj(z[kk])) / (2 * I);
        cplx wk = cexp(-2.0 * M_PI * I * (double)k / (double)L);
        for (int s = 0; s < 2; s++) {
            double p = cabs(s ? Ek - wk * Ok : Ek + wk * Ok);
            p *= p;
            long kf = k + s * M;
            long double c = ((long double)p * p - 2.0L * Q * Q) / L;
            tot += c;
            long num = kf, den = L;
            long p0 = 0, q0 = 1, p1 = 1, q1 = 0;
            long aa = num, bb = den;
            long bp = 0, bq = 1;
            while (bb) {
                long t = aa / bb, r = aa - t * bb;
                long p2 = t * p1 + p0, q2 = t * q1 + q0;
                if (q2 > Q0) break;
                p0 = p1; q0 = q1; p1 = p2; q1 = q2;
                bp = p1; bq = q1;
                aa = bb; bb = r;
            }
            double alpha = (double)kf / L;
            double best = fabs(alpha - (double)bp / bq);
            long qq = bq;
            double d2 = fabs(alpha - (double)(bp - 0) / bq);
            (void)d2;
            int qb = 0; while ((1L << (qb + 1)) <= qq) qb++;
            double u = best * X;
            int ub = u < 1 ? 0 : (int)floor(log2(u)) + 1;
            if (ub > 23) ub = 23;
            if (qb > 19) qb = 19;
            bins[qb][ub] += c;
        }
    }
    long double sc = 2 * D / sqrtl((long double)X);
    printf("%s x %ld total %.3Lf (units 2D/sqrt x)\n", name, X, tot / sc);
    for (int qb = 0; qb < 20; qb++) {
        long double rs = 0;
        for (int ub = 0; ub < 24; ub++) rs += bins[qb][ub];
        if (rs == 0) continue;
        printf("q 2^%d: %.3Lf |", qb, rs / sc);
        for (int ub = 0; ub < 24; ub++) if (bins[qb][ub] != 0) printf(" %d:%.2Lf", ub, bins[qb][ub] / sc);
        printf("\n");
    }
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
    kap("mu", mu, z);
    kap("lam", lam, z);
    int sg = 1;
    for (long n = 0; n <= X; n++) { if ((n & 1023) == 0) sg = rbit() ? 1 : -1; f[n] = (signed char)(sg * mu[n]); }
    kap("mu_blocksign10", f, z);
    return 0;
}
