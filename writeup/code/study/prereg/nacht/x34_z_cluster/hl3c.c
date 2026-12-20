#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }
int main(int argc, char **argv)
{
    long X = atol(argv[1]), W = atol(argv[2]);
    int doB = argc > 3 ? atoi(argv[3]) : 1;
    long PM = 2000000;
    char *comp = calloc(PM + 1, 1);
    double C2W = 1, C3W = 1, C2full = 1;
    double *SW = malloc((X + 1) * sizeof(double)), *Sf = malloc((X + 1) * sizeof(double));
    double *At = malloc((X + 1) * sizeof(double)), *Gt = malloc((X + 1) * sizeof(double));
    for (long d = 0; d <= X; d++) { SW[d] = 1; Sf[d] = 1; At[d] = 1; Gt[d] = 1; }
    for (long p = 2; p <= PM; p++) {
        if (comp[p]) continue;
        for (long q = 2 * p; q <= PM; q += p) comp[q] = 1;
        if (p == 2) continue;
        double dp = (double)p;
        C2full *= 1 - 1 / ((dp - 1) * (dp - 1));
        for (long d = p; d <= X; d += p) Sf[d] *= (dp - 1) / (dp - 2);
        if (W % p == 0) continue;
        C2W *= 1 - 1 / ((dp - 1) * (dp - 1));
        for (long d = p; d <= X; d += p) SW[d] *= (dp - 1) / (dp - 2);
        if (p == 3) continue;
        C3W *= (1 - 3 / dp) / ((1 - 1 / dp) * (1 - 1 / dp) * (1 - 1 / dp));
        double Ap = (dp - 2) / (dp - 3), Bp = (dp - 1) / (dp - 3);
        for (long d = p; d <= X; d += p) { At[d] *= Ap; Gt[d] *= Bp / (Ap * Ap * Ap); }
    }
    for (long d = 1; d <= X; d++) { SW[d] *= C2W; Sf[d] *= 2 * C2full; }
    int three = (W % 3 != 0);
    double dens = 1; { long w = W; for (long p = 2; p <= w; p++) if (w % p == 0) { dens *= (double)p / (p - 1); while (w % p == 0) w /= p; } }
    double *fs = calloc(X + 2, sizeof(double)), *lg = calloc(X + 2, sizeof(double));
    for (long m = 1; m <= X; m += 2) { fs[m] = gcdl(m, W) == 1 ? dens : 0; lg[m] = log((double)m); }
    double *u = malloc((X + 2) * sizeof(double)), *w = malloc((X + 2) * sizeof(double)), *F = malloc((X + 2) * sizeof(double));
    double *th = malloc((2 * X + 2) * sizeof(double));
    double binA[32] = {0}, binB[32] = {0}, binW[32] = {0}, cA[4] = {0}, cW[4] = {0};
    double ed[33];
    for (int k = 0; k <= 32; k++) ed[k] = 1 - sqrt(1 - k / 32.0);
    for (long h = 2; h < X; h += 2) {
        for (long m = 1; m <= X; m += 2) {
            w[m] = (m + h <= X ? fs[m + h] : 0) + (m - h >= 1 ? fs[m - h] : 0);
            u[m] = w[m] * fs[m];
            F[m] = m + h <= X ? fs[m] * fs[m + h] : 0;
        }
        double A = 0;
        for (long m = 1; m <= X; m += 2) {
            if (u[m] == 0) continue;
            double s = 0;
            for (long m2 = m + 2; m2 <= X; m2 += 2) s += u[m2] * (SW[m2 - m] - 1);
            A += 2 * u[m] * s + w[m] * w[m] * (fs[m] * lg[m] - fs[m] * fs[m]);
        }
        double Bv = 0;
        if (doB) {
            double sh = SW[h];
            for (long d = -X + 1; d <= X - 1; d++) {
                double v = 0;
                if ((d & 1) == 0 && d != 0 && d != -h) {
                    long a = labs(d), b = labs(d + h);
                    v = C3W * At[a] * At[b] * At[h] * Gt[gcdl(a, h)];
                    if (three) {
                        int k3 = (a % 3 == 0) + (b % 3 == 0) + (h % 3 == 0);
                        v *= k3 == 3 ? 2.25 : (k3 == 1 ? 1.125 : 0.0);
                    }
                    v -= sh;
                }
                th[d + X] = v;
            }
            for (long m = 1; m <= X; m += 2) {
                if (u[m] == 0) continue;
                double s = 0;
                const double *tp = th + X - m;
                for (long n = 1; n + h <= X; n += 2) s += F[n] * tp[n];
                Bv += u[m] * s;
            }
            for (long n = 1; n + h <= X; n += 2) {
                if (F[n] == 0) continue;
                Bv += F[n] * sh * (w[n] * (lg[n] - fs[n]) + w[n + h] * (lg[n + h] - fs[n + h]));
            }
        }
        double thv = (double)h / X;
        int b = (int)(thv * 32);
        if (b > 31) b = 31;
        binA[b] += A; binB[b] += Bv; binW[b] += 2 * Sf[h] * Sf[h] * (X - h);
        { int c = (h % 3 == 0) * 2 + (h % 5 == 0); cA[c] += A; cW[c] += 2 * Sf[h] * Sf[h] * (X - h); }
    }
    double tA = 0, tB = 0, tW = 0;
    for (int b = 0; b < 32; b++) { printf("bin %d %.10e %.10e %.10e\n", b, binA[b], binB[b], binW[b]); tA += binA[b]; tB += binB[b]; tW += binW[b]; }
    printf("x %ld\nW %ld\nsumA %.10e\nsumB %.10e\nW1 %.10e\n", X, W, tA, tB, tW);
    printf("A_over_2x2 %.5f\nmA_over_W1 %.5f\ncross2_over_W1 %.5f\n", tA / (2.0 * X * X), -tA / tW, 2 * (tB - tA) / tW);
    for (int c = 0; c < 4; c++) printf("class %d %.10e %.10e %.5f\n", c, cA[c], cW[c], -cA[c] / cW[c]);
    int be[5] = {0, 4, 9, 16, 32};
    for (int k = 0; k < 4; k++) {
        double a = 0, bb = 0, ww = 0;
        for (int b = be[k]; b < be[k + 1]; b++) { a += binA[b]; bb += binB[b]; ww += binW[b]; }
        printf("band %d  -A/W1 %.4f  2(B-A)/W1 %.4f  2B/W1 %.4f\n", k, -a / ww, 2 * (bb - a) / ww, 2 * bb / ww);
    }
    return 0;
}
