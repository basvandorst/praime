#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
#include <stdint.h>

typedef double complex cplx;
static long X, L, LS, S;

static void fft(cplx *a, long m)
{
    for (long i = 1, j = 0; i < m; i++) {
        long bit = m >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= m; len <<= 1) {
        long half = len >> 1;
        for (long k = 0; k < half; k++) {
            cplx w = cexp(-2.0 * M_PI * I * (double)k / (double)len);
            for (long i = 0; i < m; i += len) {
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v;
                a[i + k + half] = u - v;
            }
        }
    }
}

static void sieve(signed char *f, int seq)
{
    long lim = (long)sqrt((double)X) + 2;
    char *comp = calloc(lim + 1, 1);
    long *pr = malloc((lim + 1) * sizeof(long)), np = 0;
    for (long p = 2; p <= lim; p++) {
        if (comp[p]) continue;
        pr[np++] = p;
        for (long q = p * p; q <= lim; q += p) comp[q] = 1;
    }
    long SEG = 1 << 20;
    uint32_t *rem = malloc(SEG * sizeof(uint32_t));
    for (long lo = 0; lo <= X; lo += SEG) {
        long hi = lo + SEG; if (hi > X + 1) hi = X + 1;
        for (long n = lo; n < hi; n++) { rem[n - lo] = (uint32_t)n; f[n] = 1; }
        for (long i = 0; i < np; i++) {
            long p = pr[i];
            long st = ((lo + p - 1) / p) * p;
            if (st == 0) st = p;
            for (long n = st; n < hi; n += p) {
                int e = 0;
                while (rem[n - lo] % p == 0) { rem[n - lo] /= p; e++; }
                if (seq == 0) f[n] = e >= 2 ? 0 : -f[n];
                else if (e & 1) f[n] = -f[n];
            }
        }
        for (long n = lo; n < hi; n++) if (rem[n - lo] > 1) f[n] = -f[n];
    }
    f[0] = 0;
    free(rem); free(comp); free(pr);
}

int main(int argc, char **argv)
{
    if (argc < 5) { fprintf(stderr, "usage: big x seq(0 mu,1 lam) out log2LS\n"); return 1; }
    X = atol(argv[1]);
    int seq = atoi(argv[2]);
    L = 1; while (L < 2 * X) L <<= 1;
    LS = 1L << atoi(argv[4]);
    if (LS > L) LS = L;
    S = L / LS;
    signed char *f = malloc(X + 1);
    sieve(f, seq);
    cplx *z = malloc(LS * sizeof(cplx));
    long T12 = 1 << 12;
    cplx *ta = malloc(T12 * sizeof(cplx)), *tb = malloc((LS / T12 + 1) * sizeof(cplx));
    FILE *fo = fopen(argv[3], "w");
    for (int odd = 0; odd < 2; odd++) {
        long Q = 0, sum = 0;
        for (long n = 1; n <= X; n++) if (!odd || (n & 1)) { Q += f[n] * f[n]; sum += f[n]; }
        long double i4 = 0;
        for (long r = 0; r < S; r++) {
            for (long m = 0; m < LS; m++) z[m] = 0;
            for (long t = 0; t < S; t++) {
                long base = t * LS;
                if (base > X) break;
                cplx w = cexp(-2.0 * M_PI * I * (double)((t * r) % S) / (double)S);
                long top = X - base + 1; if (top > LS) top = LS;
                signed char *fp = f + base;
                for (long m = 0; m < top; m++) {
                    int v = fp[m];
                    if (!v) continue;
                    if (odd && !((base + m) & 1)) continue;
                    if (v > 0) z[m] += w; else z[m] -= w;
                }
            }
            for (long k = 0; k < T12; k++) ta[k] = cexp(-2.0 * M_PI * I * (double)(k * r) / (double)L);
            for (long k = 0; k <= LS / T12; k++) tb[k] = cexp(-2.0 * M_PI * I * (double)((k * T12 * r) % L) / (double)L);
            for (long m = 0; m < LS; m++) z[m] *= ta[m & (T12 - 1)] * tb[m / T12];
            fft(z, LS);
            for (long j = 0; j < LS; j++) {
                double p = creal(z[j]) * creal(z[j]) + cimag(z[j]) * cimag(z[j]);
                i4 += (long double)p * p;
            }
        }
        i4 /= L;
        long double D = ((long double)Q * Q - Q) / 2, T = (i4 - (long double)Q * Q) / 2;
        const char *nm = seq == 0 ? (odd ? "mu_odd" : "mu") : (odd ? "lam_odd" : "lam");
        fprintf(fo, "%s x %ld Q %ld sum %ld T %.3Lf D %.0Lf kappa %.9Lf z %.4Lf\n", nm, X, Q, sum, T, D, T / D, (T / D - 1) * sqrtl((long double)X));
        fflush(fo);
    }
    fclose(fo);
    return 0;
}
