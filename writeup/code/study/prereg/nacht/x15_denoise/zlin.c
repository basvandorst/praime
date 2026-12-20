#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

int main(int argc, char **argv)
{
    if (argc < 5) { fprintf(stderr, "usage: zlin zerofile nzeros x G\n"); return 1; }
    long nz = atol(argv[2]);
    double X = atof(argv[3]);
    long G = atol(argv[4]);
    double *g = malloc(nz * sizeof(double));
    FILE *f = fopen(argv[1], "r");
    long n = 0;
    while (n < nz && fscanf(f, "%lf", &g[n]) == 1) n++;
    fclose(f);
    nz = n;
    long M = G + 1;
    double *t = malloc(M * sizeof(double));
    for (long k = 0; k < G; k++) t[k] = ((double)k + 0.5) * X / G;
    t[G] = X;
    double *dz = calloc(M, sizeof(double));
    double complex *zx = malloc(nz * sizeof(double complex));
    for (long k = 0; k < M; k++) {
        double lt = log(t[k]), st = sqrt(t[k]);
        for (long j = 0; j < nz; j++) {
            double complex v = st * cexp(I * g[j] * lt) / (0.5 + I * g[j]);
            if (k == G) zx[j] = v;
            dz[k] += -2.0 * creal(v);
        }
    }
    double len = X / G;
    long double vr = 0, vd = 0;
    for (long k = 0; k < G; k++) {
        long a = G - 1 - k;
        double e = 2.0 * (dz[a] + dz[G] - dz[k]);
        vr += (long double)e * e * len / 2;
        long double s = 0;
        for (long j = 0; j < nz; j++) {
            double complex rho = 0.5 + I * g[j];
            double complex A = (sqrt(t[a]) * cexp(I * g[j] * log(t[a])) - sqrt(t[k]) * cexp(I * g[j] * log(t[k]))) / rho + zx[j];
            s += 2.0L * (creal(A) * creal(A) + cimag(A) * cimag(A));
        }
        vd += 4.0L * s * len / 2;
    }
    printf("x %.0f nzeros %ld sumElin2_zeros %.10Le sumElin2_diag %.10Le\n", X, nz, vr, vd);
    return 0;
}
