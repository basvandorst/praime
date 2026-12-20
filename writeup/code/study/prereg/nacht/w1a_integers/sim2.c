#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#define GMAX 100.0
#define NL 9
static const int LAGS[NL] = {1, 2, 4, 8, 16, 30, 60, 100, 150};
static double zs[400];

static int model_zeros(int q) {
    int n = 1, c = 0;
    for (;;) {
        double target = n - 0.5, lo = 2 * M_PI / q, hi = 2000;
        for (int i = 0; i < 80; i++) {
            double mid = (lo + hi) / 2;
            double f = mid / (2 * M_PI) * log(q * mid / (2 * M_PI * M_E));
            if (f < target) lo = mid; else hi = mid;
        }
        if (hi > GMAX) break;
        zs[c++] = hi;
        n++;
    }
    return c;
}

static double urand(void) { return (rand() + 0.5) / ((double)RAND_MAX + 1); }

int main(int argc, char **argv) {
    int K = atoi(argv[1]), draws = atoi(argv[2]);
    srand(777);
    double h = log(10.0) / 100, u0 = 6 * log(10.0);
    int nk = K + 1;
    double complex *z = malloc(sizeof(double complex) * nk);
    double *sf = malloc(sizeof(double) * NL);
    FILE *g = fopen("groups.txt", "r");
    int d, phi, ng;
    while (fscanf(g, "%d %d %d", &d, &phi, &ng) == 3) {
        int q[64], re[64], wt[64];
        for (int i = 0; i < ng; i++) if (fscanf(g, "%d %d %d", &q[i], &re[i], &wt[i]) != 3) return 1;
        double s1[NL] = {0}, s2[NL] = {0};
        for (int dr = 0; dr < draws; dr++) {
            double th[NL] = {0}, ms[NL] = {0};
            for (int i = 0; i < ng; i++) {
                int nz = model_zeros(q[i]);
                for (int k = 0; k < nk; k++) z[k] = 0;
                int sides = re[i] ? 1 : 2;
                for (int s = 0; s < sides; s++)
                    for (int j = 0; j < nz; j++) {
                        double gm = s ? -zs[j] : zs[j];
                        double complex c = 1.0 / (0.5 + I * gm);
                        double ph = 2 * M_PI * urand();
                        double complex e = cexp(I * (gm * u0 + ph)), st = cexp(I * gm * h);
                        double wgt = 1.0 / (0.25 + gm * gm);
                        for (int l = 0; l < NL; l++) th[l] += wt[i] * (re[i] ? 2.0 : 1.0) * wgt * (2 - 2 * cos(gm * LAGS[l] * h)) / phi;
                        if (re[i]) { for (int k = 0; k < nk; k++) { z[k] += 2 * creal(c * e); e *= st; } }
                        else { for (int k = 0; k < nk; k++) { z[k] += c * e; e *= st; } }
                    }
                for (int l = 0; l < NL; l++) {
                    int m = LAGS[l];
                    double acc = 0;
                    for (int k = 0; k + m < nk; k++) { double complex dd = z[k + m] - z[k]; acc += creal(dd) * creal(dd) + cimag(dd) * cimag(dd); }
                    ms[l] += wt[i] * acc / (nk - m) / phi;
                }
            }
            for (int l = 0; l < NL; l++) { double r = ms[l] / th[l]; s1[l] += r; s2[l] += r * r; }
        }
        printf("%d", d);
        for (int l = 0; l < NL; l++) { double mu = s1[l] / draws; printf(" %.4f %.4f", mu, sqrt(s2[l] / draws - mu * mu)); }
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
