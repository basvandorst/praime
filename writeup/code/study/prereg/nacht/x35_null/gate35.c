#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
int main(int argc, char **argv)
{
    long X = atol(argv[1]), z = atol(argv[2]);
    long nrand = argc > 3 ? atol(argv[3]) : 0;
    long N = X / 2;
    long pr[32]; int np = 0;
    for (long p = 3; p <= z; p += 2) { int c = 0; for (long q = 3; q * q <= p; q += 2) if (p % q == 0) c = 1; if (!c) pr[np++] = p; }
    double w = 2; for (int i = 0; i < np; i++) w *= (double)pr[i] / (pr[i] - 1);
    double *S = malloc(N * sizeof(double));
    for (long j = 1; j < N; j++) { double s = 2; for (int i = 0; i < np; i++) { long l = pr[i]; s *= (j % l == 0) ? (double)l / (l - 1) : (double)l * (l - 2) / ((double)(l - 1) * (l - 1)); } S[j] = s; }
    long total = 1; for (int i = 0; i < np; i++) total *= pr[i];
    long cnt = nrand ? nrand : total;
    double *f = malloc(N * sizeof(double)), *P = malloc((N + 1) * sizeof(double));
    long double bE2[4] = {0,0,0,0}, bL2[4] = {0,0,0,0}, bLE[4] = {0,0,0,0}, sE = 0, sD = 0, tot2 = 0;
    int edges[5] = {0, 4, 9, 16, 32};
    unsigned long long rs = 88172645463325252ULL;
    for (long idx = 0; idx < cnt; idx++) {
        long b[32], t = idx;
        for (int i = 0; i < np; i++) {
            if (nrand) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; b[i] = (long)((rs >> 16) % (unsigned long long)pr[i]); }
            else { b[i] = t % pr[i]; t /= pr[i]; }
        }
        long ns = 0;
        for (long k = 0; k < N; k++) { int ok = 1; for (int i = 0; i < np; i++) if (k % pr[i] == b[i]) { ok = 0; break; } f[k] = ok ? w : 0; ns += ok; }
        P[0] = 0; for (long k = 0; k < N; k++) P[k + 1] = P[k] + f[k] - 2;
        sD += (long double)w * w * w * w * ns * (ns - 1) / 2;
        long double one = 0, oneL = 0, oneLE = 0;
        for (long j = 1; j < N; j++) {
            double r = 0;
            for (long k = 0; k + j < N; k++) r += f[k] * f[k + j];
            double e = r - S[j] * (double)(X - 2 * j);
            double l2 = 2 * (P[N - j] + P[N] - P[j]);
            int bb = (int)(2.0 * j * 32 / X); if (bb > 31) bb = 31;
            int g = 0; while (bb >= edges[g + 1]) g++;
            bE2[g] += (long double)e * e; bL2[g] += (long double)l2 * l2; bLE[g] += (long double)l2 * e; sE += e; one += (long double)e * e; oneL += (long double)l2 * l2; oneLE += (long double)l2 * e;
        }
        tot2 += one * one; if (getenv("DUMP")) fprintf(stderr, "%.10Le %.10Le %.10Le %ld\n", one, oneL, oneLE, ns);
        if (idx < 3) { printf("combo %ld res", idx); for (int i = 0; i < np; i++) printf(" %ld", b[i]); printf(" sumE2 %.12Le\n", one); }
    }
    long double m = (bE2[0] + bE2[1] + bE2[2] + bE2[3]) / cnt;
    printf("x %ld z %ld w %.12f combos %ld\n", X, z, w, cnt);
    printf("mean_sumE2 %.12Le sd_single %.6Le\n", m, sqrtl(tot2 / cnt - m * m));
    printf("mean_sumE %.6Le\nmean_diag %.12Le\n", sE / cnt, sD / cnt);
    for (int g = 0; g < 4; g++) printf("band %d E2 %.12Le L2 %.12Le LE %.12Le\n", g, bE2[g] / cnt, bL2[g] / cnt, bLE[g] / cnt);
    printf("tot E2 %.12Le L2 %.12Le LE %.12Le\n", m, (bL2[0] + bL2[1] + bL2[2] + bL2[3]) / cnt, (bLE[0] + bLE[1] + bLE[2] + bLE[3]) / cnt);
    return 0;
}
