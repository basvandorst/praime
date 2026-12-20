#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

enum { MAXF = 400 };
static long X, N, half;
static long *J;
static double *R, *V;
static int deg, nprm, weighted;
static long prm[16] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59};

static int feats(long j, double *g)
{
    double Y = (double)(X - 2 * j), t = Y / X, L = log(Y);
    long m = j;
    while (m % 2 == 0) m /= 2;
    double F = 0;
    for (long p = 3; p * p <= m; p += 2) {
        if (m % p) continue;
        F += log((double)p) * p / ((double)(p - 1) * (p - 1));
        while (m % p == 0) m /= p;
    }
    if (m > 1) F += log((double)m) * m / ((double)(m - 1) * (m - 1));
    double P[64];
    double u = 2 * t - 1;
    P[0] = 1; P[1] = u;
    for (int d = 2; d <= deg; d++) P[d] = ((2 * d - 1) * u * P[d - 1] - (d - 1) * P[d - 2]) / d;
    int n = 0;
    g[n++] = L; g[n++] = L * L; g[n++] = F; g[n++] = F * L;
    for (int d = 0; d <= deg; d++) g[n++] = P[d];
    for (int i = 0; i < nprm; i++) {
        double ind = j % prm[i] == 0 ? 1 : 0;
        for (int d = 0; d <= deg; d++) g[n++] = ind * P[d];
    }
    return n;
}

static int solve(int n, double *M, double *b, double *x)
{
    double *a = malloc(n * (n + 1) * sizeof(double));
    for (int i = 0; i < n; i++) { for (int k = 0; k < n; k++) a[i * (n + 1) + k] = M[i * n + k]; a[i * (n + 1) + n] = b[i]; }
    for (int i = 0; i < n; i++) {
        int piv = i;
        for (int r = i + 1; r < n; r++) if (fabs(a[r * (n + 1) + i]) > fabs(a[piv * (n + 1) + i])) piv = r;
        for (int k = 0; k <= n; k++) { double t = a[i * (n + 1) + k]; a[i * (n + 1) + k] = a[piv * (n + 1) + k]; a[piv * (n + 1) + k] = t; }
        if (fabs(a[i * (n + 1) + i]) < 1e-300) return 0;
        for (int r = 0; r < n; r++) {
            if (r == i) continue;
            double f = a[r * (n + 1) + i] / a[i * (n + 1) + i];
            for (int k = i; k <= n; k++) a[r * (n + 1) + k] -= f * a[i * (n + 1) + k];
        }
    }
    for (int i = 0; i < n; i++) x[i] = a[i * (n + 1) + n] / a[i * (n + 1) + i];
    free(a);
    return 1;
}

int main(int argc, char **argv)
{
    X = atol(argv[1]);
    FILE *f = fopen(argv[2], "r");
    deg = atoi(argv[3]); nprm = atoi(argv[4]); weighted = atoi(argv[5]);
    long K = argc > 6 ? atol(argv[6]) : 2048;
    half = X / 2 - 1;
    J = malloc(half * sizeof(long)); R = malloc(half * sizeof(double)); V = malloc(half * sizeof(double));
    long double rr;
    N = 0;
    while (fscanf(f, "%ld %Le %le", &J[N], &rr, &V[N]) == 3) { R[N] = (double)rr; N++; }
    double g[MAXF];
    int nf = feats(1, g);
    double *M = calloc(nf * nf, sizeof(double)), *b = calloc(nf, sizeof(double)), *beta = malloc(nf * sizeof(double));
    long double ex = 0;
    for (long i = 0; i < N; i++) {
        ex += R[i];
        feats(J[i], g);
        double y = R[i] / V[i], w = weighted ? V[i] * V[i] : 1;
        for (int a = 0; a < nf; a++) { b[a] += w * g[a] * y; for (int c = 0; c < nf; c++) M[a * nf + c] += w * g[a] * g[c]; }
    }
    double scale[MAXF];
    for (int a = 0; a < nf; a++) scale[a] = sqrt(M[a * nf + a]) + 1e-300;
    for (int a = 0; a < nf; a++) { b[a] /= scale[a]; for (int c = 0; c < nf; c++) M[a * nf + c] /= scale[a] * scale[c]; }
    solve(nf, M, b, beta);
    for (int a = 0; a < nf; a++) beta[a] /= scale[a];
    int Ps[4] = {32, 128, 512, 2048};
    printf("x %ld nf %d deg %d nprm %d w %d exact %.6Le", X, nf, deg, nprm, weighted, ex);
    for (int pi = 0; pi < 4; pi++) {
        int P = Ps[pi];
        if (K / P < 2) continue;
        long double tot = 0;
        for (int s = 0; s < P; s++) {
            long lo = 1 + half * s / P, hi = 1 + half * (s + 1) / P;
            long double se = 0, see = 0;
            for (long jj = lo; jj < hi; jj++) {
                long i = jj - 1;
                feats(J[i], g);
                double pred = 0;
                for (int a = 0; a < nf; a++) pred += beta[a] * g[a];
                long double e = R[i] - V[i] * pred;
                se += e; see += e * e;
            }
            long n = hi - lo;
            long double var = (see - se * se / n) / (n - 1);
            tot += (long double)n * n * var / ((double)K / P);
        }
        printf(" se%d %.4Le", P, sqrtl(tot));
    }
    printf("\n");
    return 0;
}
