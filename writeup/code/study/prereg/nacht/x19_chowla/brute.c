#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static long X;
static int *mu, *lam;
static long *ker;

static void sieve(void)
{
    mu = malloc((X + 2) * sizeof(int));
    lam = malloc((X + 2) * sizeof(int));
    ker = malloc((X + 2) * sizeof(long));
    long *rem = malloc((X + 2) * sizeof(long));
    for (long n = 0; n <= X; n++) { mu[n] = 1; lam[n] = 1; ker[n] = 1; rem[n] = n; }
    for (long p = 2; p <= X; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= X; n += p) {
            int e = 0;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            if (e >= 2) mu[n] = 0; else mu[n] = -mu[n];
            if (e & 1) { lam[n] = -lam[n]; ker[n] *= p; }
        }
    }
    free(rem);
}

static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }

static int cmpl(const void *a, const void *b) { long x = *(const long *)a, y = *(const long *)b; return x < y ? -1 : x > y; }

static long pairker(long a, long b)
{
    long ka = ker[a], kb = ker[b], g = gcdl(ka, kb);
    return (ka / g) * (kb / g);
}

static void run(int *f, const char *name, long rmfseed, int nrmf)
{
    long Q = 0;
    for (long n = 1; n <= X; n++) Q += f[n] * f[n];
    long double D = ((long double)Q * Q - Q) / 2;
    long double T = 0;
    for (long h = 1; h < X; h++) {
        long r = 0;
        for (long n = 1; n + h <= X; n++) r += f[n] * f[n + h];
        T += (long double)r * r;
    }
    long *buf = malloc(X * sizeof(long));
    long double S = 0, A = 0;
    for (long h = 1; h < X; h++) {
        long c = 0;
        for (long n = 1; n + h <= X; n++) if (f[n] && f[n + h]) buf[c++] = pairker(n, n + h);
        qsort(buf, c, sizeof(long), cmpl);
        for (long i = 0; i < c;) {
            long j = i;
            while (j < c && buf[j] == buf[i]) j++;
            S += (long double)(j - i) * (j - i - 1) / 2;
            i = j;
        }
        for (long n = 1; n + 2 * h <= X; n++) if (f[n] && f[n + h] && f[n + 2 * h] && pairker(n, n + 2 * h) == 1) A += 1;
    }
    free(buf);
    long double pred = D + 4 * S + 2 * A;
    printf("%s x %ld Q %ld D %.0Lf T %.0Lf S_sq %.0Lf A_sq %.0Lf kappa %.9Lf kappa_sq %.9Lf resid %.9Lf\n", name, X, Q, D, T, S, A, T / D, pred / D, (T - pred) / D);
    fflush(stdout);
}

int main(int argc, char **argv)
{
    X = atol(argv[1]);
    sieve();
    run(mu, "mu", 0, 0);
    run(lam, "lam", 0, 0);
    return 0;
}
