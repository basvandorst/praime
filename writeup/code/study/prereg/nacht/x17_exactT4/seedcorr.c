#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static unsigned long long rng;
static unsigned long long xr(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }

static void draw(long X, long K, unsigned long long seed, double *u)
{
    rng = seed * 2654435761ULL + 1;
    long half = X / 2 - 1, per = K / 32;
    for (int s = 0; s < 32; s++) {
        long lo = 1 + half * s / 32, hi = 1 + half * (s + 1) / 32;
        for (long i = 0; i < per; i++) {
            long j = lo + (long)(xr() % (unsigned long long)(hi - lo));
            u[s * per + i] = (double)(j - lo) / (hi - lo);
        }
    }
}

int main(int argc, char **argv)
{
    long X = atol(argv[1]), K = atol(argv[2]);
    long d = atol(argv[3]);
    double *a = malloc(K * sizeof(double)), *b = malloc(K * sizeof(double));
    double sumc = 0, sumc_first = 0;
    int n = 0;
    for (unsigned long long s = 100; s < 140; s++) {
        draw(X, K, s, a); draw(X, K, s + d, b);
        double ma = 0, mb = 0, sab = 0, saa = 0, sbb = 0;
        for (long i = 0; i < K; i++) { ma += a[i]; mb += b[i]; }
        ma /= K; mb /= K;
        for (long i = 0; i < K; i++) { sab += (a[i] - ma) * (b[i] - mb); saa += (a[i] - ma) * (a[i] - ma); sbb += (b[i] - mb) * (b[i] - mb); }
        sumc += sab / sqrt(saa * sbb);
        n++;
    }
    printf("X %ld K %ld seed gap %ld: mean corr of within-stratum positions %.4f (independent: 0 +- %.4f)\n", X, K, d, sumc / n, 1 / sqrt((double)K * n));
    return 0;
}
