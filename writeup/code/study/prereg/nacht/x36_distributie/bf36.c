#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }
int main(int argc, char **argv)
{
    long X = atol(argv[1]), W = atol(argv[2]), Y = atol(argv[3]);
    long PM = 2000000;
    char *comp = calloc(PM + 1, 1);
    double C2W = 1;
    double *SW = malloc((X + 1) * sizeof(double));
    for (long d = 0; d <= X; d++) SW[d] = 1;
    for (long p = 2; p <= PM; p++) {
        if (comp[p]) continue;
        for (long q = 2 * p; q <= PM; q += p) comp[q] = 1;
        if (p == 2) continue;
        double dp = (double)p;
        if (W % p == 0) continue;
        C2W *= 1 - 1 / ((dp - 1) * (dp - 1));
        for (long d = p; d <= X; d += p) SW[d] *= (dp - 1) / (dp - 2);
    }
    for (long d = 1; d <= X; d++) SW[d] *= C2W;
    double dens = 1; { long w = W; for (long p = 2; p <= w; p++) if (w % p == 0) { dens *= (double)p / (p - 1); while (w % p == 0) w /= p; } }
    double *fs = calloc(X + 2, sizeof(double)), *lg = calloc(X + 2, sizeof(double));
    for (long m = 1; m <= X; m += 2) { fs[m] = gcdl(Y + m, W) == 1 ? dens : 0; lg[m] = log((double)(Y + m)); }
    double *u = malloc((X + 2) * sizeof(double)), *w = malloc((X + 2) * sizeof(double));
    double od[8] = {0}, dg[8] = {0};
    for (long h = 2; h < X; h += 2) {
        for (long m = 1; m <= X; m += 2) {
            w[m] = (m + h <= X ? fs[m + h] : 0) + (m - h >= 1 ? fs[m - h] : 0);
            u[m] = w[m] * fs[m];
        }
        double A = 0, Dg = 0;
        for (long m = 1; m <= X; m += 2) {
            if (u[m] == 0) continue;
            double s = 0;
            for (long m2 = m + 2; m2 <= X; m2 += 2) s += u[m2] * (SW[m2 - m] - 1);
            A += 2 * u[m] * s; Dg += w[m] * w[m] * (fs[m] * lg[m] - fs[m] * fs[m]);
        }
        long j = h / 2;
        int bb = (int)(2.0 * j * 32 / X); if (bb > 31) bb = 31;
        int band = bb < 4 ? 0 : bb < 9 ? 1 : bb < 16 ? 2 : 3;
        int c = band * 2 + (j % 3 == 0);
        od[c] += A; dg[c] += Dg;
    }
    double to = 0, td = 0;
    for (int c = 0; c < 8; c++) { printf("cell %d od %.12e diag %.12e\n", c, od[c], dg[c]); to += od[c]; td += dg[c]; }
    printf("x %ld W %ld y %ld od %.12e diag %.12e total %.12e\n", X, W, Y, to, td, to + td);
    return 0;
}
