#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

#define GMAX 50.0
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
    srand(12345);
    double h = log(10.0) / 100, u0 = 6 * log(10.0);
    int nk = K + 1;
    double *fp = malloc(sizeof(double) * nk), *ft = malloc(sizeof(double) * nk);
    double complex *z = malloc(sizeof(double complex) * nk);
    FILE *g = fopen("groups.txt", "r");
    int d, phi, ng;
    while (fscanf(g, "%d %d %d", &d, &phi, &ng) == 3) {
        int q[64], re[64], wt[64];
        for (int i = 0; i < ng; i++) if (fscanf(g, "%d %d %d", &q[i], &re[i], &wt[i]) != 3) return 1;
        double sm_p = 0, sm_t = 0, s2_p = 0, s2_t = 0, sv_p = 0, sv_t = 0, sr_p = 0, sr_t = 0;
        for (int dr = 0; dr < draws; dr++) {
            for (int k = 0; k < nk; k++) fp[k] = ft[k] = 0;
            double vp = 0, vt = 0, mp = 0, mt = 0;
            for (int i = 0; i < ng; i++) {
                int nz = model_zeros(q[i]);
                for (int k = 0; k < nk; k++) z[k] = 0;
                double S = 0, W = 0;
                int sides = re[i] ? 1 : 2;
                for (int s = 0; s < sides; s++)
                    for (int j = 0; j < nz; j++) {
                        double gm = s ? -zs[j] : zs[j];
                        double complex c = 1.0 / (0.5 + I * gm);
                        double ph = 2 * M_PI * urand();
                        double complex e = cexp(I * (gm * u0 + ph)), st = cexp(I * gm * h);
                        double wgt = 1.0 / (0.25 + gm * gm);
                        if (re[i]) {
                            for (int k = 0; k < nk; k++) { z[k] += 2 * creal(c * e); e *= st; }
                            S += 2 * wgt; W += 2 * wgt * wgt;
                        } else {
                            for (int k = 0; k < nk; k++) { z[k] += c * e; e *= st; }
                            S += wgt; W += wgt * wgt;
                        }
                    }
                for (int k = 0; k < nk; k++) {
                    double a = creal(z[k]), b = cimag(z[k]);
                    double sq = a * a + b * b;
                    fp[k] += wt[i] * sq / phi;
                    ft[k] += wt[i] * (re[i] ? (a - 1) * (a - 1) : sq) / phi;
                }
                if (re[i]) { vp += 2 * S * S - 3 * W; vt += 2 * S * S - 3 * W + 4 * S; mp += S; mt += S + 1; }
                else { vp += 4 * (S * S - W); vt += 4 * (S * S - W); mp += 2 * S; mt += 2 * S; }
            }
            vp /= (double)phi * phi; vt /= (double)phi * phi; mp /= phi; mt /= phi;
            double ap = 0, at = 0;
            for (int k = 0; k < nk; k++) { ap += fp[k]; at += ft[k]; }
            ap /= nk; at /= nk;
            double wp = 0, wt2 = 0;
            for (int k = 0; k < nk; k++) { wp += (fp[k] - ap) * (fp[k] - ap); wt2 += (ft[k] - at) * (ft[k] - at); }
            wp /= nk; wt2 /= nk;
            sm_p += ap - mp; s2_p += (ap - mp) * (ap - mp);
            sm_t += at - mt; s2_t += (at - mt) * (at - mt);
            double rp = wp / vp, rt = wt2 / vt;
            sv_p += rp; sr_p += rp * rp; sv_t += rt; sr_t += rt * rt;
        }
        double n = draws;
        printf("%d sd_mean_psi %.6f sd_mean_th %.6f varratio_psi %.4f sd %.4f varratio_th %.4f sd %.4f\n", d,
               sqrt(s2_p / n), sqrt(s2_t / n), sv_p / n, sqrt(sr_p / n - (sv_p / n) * (sv_p / n)), sv_t / n,
               sqrt(sr_t / n - (sv_t / n) * (sv_t / n)));
        fflush(stdout);
    }
    return 0;
}
