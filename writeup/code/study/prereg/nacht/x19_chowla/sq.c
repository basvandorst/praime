#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

static long X;
static uint64_t *ker;
static signed char *mu;

static uint64_t gcdu(uint64_t a, uint64_t b) { while (b) { uint64_t t = a % b; a = b; b = t; } return a; }

int main(int argc, char **argv)
{
    X = atol(argv[1]);
    mu = malloc(X + 2);
    ker = malloc((X + 2) * sizeof(uint64_t));
    long *rem = malloc((X + 2) * sizeof(long));
    for (long n = 0; n <= X; n++) { mu[n] = 1; ker[n] = 1; rem[n] = n; }
    for (long p = 2; p <= X; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= X; n += p) {
            int e = 0;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            mu[n] = e >= 2 ? 0 : -mu[n];
            if (e & 1) ker[n] *= p;
        }
    }
    long HS = 1; while (HS < 4 * X) HS <<= 1;
    uint64_t *hk = malloc(HS * sizeof(uint64_t));
    int *hc = calloc(HS, sizeof(int));
    long *vis = malloc((X + 2) * sizeof(long));
    long double Smu = 0, Slam = 0;
    for (int which = 0; which < 2; which++) {
        long double S = 0;
        for (long h = 1; h < X; h++) {
            long nv = 0;
            for (long n = 1; n + h <= X; n++) {
                if (which == 0 && (!mu[n] || !mu[n + h])) continue;
                uint64_t a = ker[n], b = ker[n + h], g = gcdu(a, b);
                uint64_t k = (a / g) * (b / g);
                uint64_t i = (k * 0x9E3779B97F4A7C15ULL) >> 20 & (HS - 1);
                while (hc[i] && hk[i] != k) i = (i + 1) & (HS - 1);
                if (!hc[i]) { hk[i] = k; vis[nv++] = i; }
                S += hc[i];
                hc[i]++;
            }
            for (long t = 0; t < nv; t++) hc[vis[t]] = 0;
        }
        if (which == 0) Smu = S; else Slam = S;
    }
    long Q = 0;
    for (long n = 1; n <= X; n++) Q += mu[n] * mu[n];
    long double Dm = ((long double)Q * Q - Q) / 2, Dl = ((long double)X * X - X) / 2;
    printf("x %ld S_mu %.0Lf S_lam %.0Lf sq_mu %.7Lf sq_lam %.7Lf zsq_mu %.3Lf zsq_lam %.3Lf\n", X, Smu, Slam, 2 * Smu / Dm, 2 * Slam / Dl, 2 * Smu / Dm * sqrtl((long double)X), 2 * Slam / Dl * sqrtl((long double)X));
    return 0;
}
