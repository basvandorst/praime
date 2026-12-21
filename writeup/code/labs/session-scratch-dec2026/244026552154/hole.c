#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(void) {
    long H = 40000000;
    char *comp = calloc(H + 1, 1);
    double *g = malloc((H + 1) * sizeof(double));
    for (long i = 0; i <= H; i++) g[i] = 1.0;
    double C2 = 1.0;
    for (long p = 2; p <= H; p++) {
        if (comp[p]) continue;
        for (long m = 2 * p; m <= H; m += p) comp[m] = 1;
        if (p == 2) continue;
        C2 *= 1.0 - 1.0 / ((double)(p - 1) * (p - 1));
        double f = (double)(p - 1) / (p - 2);
        for (long m = p; m <= H; m += p) g[m] *= f;
    }
    long cuts[5] = {4000, 40000, 400000, 4000000, 40000000};
    int qs[4] = {1, 3, 5, 7};
    for (int qi = 0; qi < 4; qi++) {
        int q = qs[qi];
        if (q > 1) printf("q = %d, predicted slope for v = 0: %.4f per ln H\n", q, -(q - 1.0) / (2.0 * q));
        else printf("all h, predicted slope -0.5 per ln H\n");
        for (int v = 0; v < q; v++) {
            double sum = 0, prev = 0; int c = 0;
            printf("  v = %d:", v);
            for (long h = 1; h <= H; h++) {
                if (h % q == v) {
                    double s = (h & 1) ? 0.0 : 2 * C2 * g[h];
                    if (q > 1) s /= (h % q == 0) ? (double)q / (q - 1) : 1.0 - 1.0 / ((q - 1.0) * (q - 1.0));
                    sum += s - 1.0;
                }
                if (h == cuts[c]) {
                    if (c) printf("  %.3f (slope %.3f)", sum, (sum - prev) / log(10.0));
                    else printf("  %.3f", sum);
                    prev = sum; c++;
                }
            }
            printf("\n");
        }
    }
    return 0;
}
