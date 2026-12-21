#include <stdio.h>
#include <stdlib.h>
#include <math.h>
double omega(double u) {
    int N = 200000;
    double h = 1.0 / N;
    int M = (int)((u - 1.0) / h) + 1;
    double *w = malloc((M + 2) * sizeof(double));
    double *I = malloc((M + 2) * sizeof(double));
    for (int i = 0; i <= M + 1; i++) { double t = 1.0 + i * h; w[i] = (t <= 2.0) ? 1.0 / t : 0; }
    I[0] = 0;
    for (int i = 1; i <= M + 1; i++) I[i] = I[i-1] + 0.5 * h * (w[i-1] + w[i]);
    for (int i = 0; i <= M + 1; i++) {
        double t = 1.0 + i * h;
        if (t <= 2.0) continue;
        int j = (int)((t - 2.0) / h);
        double Ij = I[j] + (I[j+1] - I[j]) * ((t - 2.0) / h - j);
        w[i] = (1.0 + Ij) / t;
        I[i] = I[i-1] + 0.5 * h * (w[i-1] + w[i]);
    }
    double r = w[M];
    free(w); free(I);
    return r;
}
int main(void) {
    double g = 0.5772156649015329;
    printf("e^gamma*omega(u) for u = 1/c:\n");
    double cs[6] = {0.5615, 0.4027, 0.405, 0.3099, 0.2499, 0.5};
    for (int i = 0; i < 6; i++) printf("  c = %.4f  u = %.4f  e^g omega = %.5f\n", cs[i], 1/cs[i], exp(g) * omega(1/cs[i]));
    long H = 20000000;
    char *comp = calloc(H + 1, 1);
    double C2 = 1, K = 0;
    for (long p = 2; p <= H; p++) {
        if (comp[p]) continue;
        for (long m = 2*p; m <= H; m += p) comp[m] = 1;
        if (p == 2) continue;
        C2 *= 1 - 1.0 / ((p - 1.0) * (p - 1.0));
        K += log((p - 1.0) / (p - 2.0)) / (p - 1.0);
    }
    printf("2C2 = %.7f  K = ln(2C2) + sum = %.7f nats (repo: 0.7627474)\n", 2*C2, log(2*C2) + K);
    printf("gamma + ln 2pi = %.6f  B = 1 - gamma - ln 2pi = %.6f  2 + gamma - ln 4pi = %.6f\n", g + log(2*M_PI), 1 - g - log(2*M_PI), 2 + g - log(4*M_PI));
    return 0;
}
