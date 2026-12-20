#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc, char **argv)
{
    long X = atol(argv[1]), Y = atol(argv[2]);
    long N = X / 2, top = Y + X + 2;
    char *comp = calloc(top + 1, 1);
    double *lam = calloc(top + 1, sizeof(double));
    for (long p = 2; p <= top; p++) {
        if (comp[p]) continue;
        for (long m = 2 * p; m <= top; m += p) comp[m] = 1;
        for (long q = p; q <= top; q *= p) lam[q] = log((double)p);
    }
    double *f = malloc(N * sizeof(double)), *fs = malloc(N * sizeof(double)), *ph = malloc(N * sizeof(double));
    long double psi = 0; long npr = 0;
    for (long i = 0; i < N; i++) {
        long n = Y + 1 + 2 * i;
        f[i] = lam[n];
        fs[i] = (n % 3 && n % 5 && n % 7 && n % 11) ? 4.8125 : 0.0;
        ph[i] = f[i] - fs[i];
        psi += f[i];
        if (!comp[n] && n > 1) npr++;
    }
    double C2 = 0.66016181584686957;
    for (long p = 3; p < 3; p += 2) {
        int pr = 1;
        for (long d = 3; d * d <= p; d += 2) if (p % d == 0) { pr = 0; break; }
        if (pr) C2 *= 1.0 - 1.0 / ((double)(p - 1) * (p - 1));
    }
    long double sE2 = 0, sL2 = 0, sLE = 0, sQ2 = 0, sD = 0;
    for (long j = 1; j < N; j++) {
        long h = 2 * j;
        double S = 2 * C2;
        long m = h;
        while (m % 2 == 0) m /= 2;
        for (long p = 3; p * p <= m; p += 2) if (m % p == 0) { S *= (double)(p - 1) / (p - 2); while (m % p == 0) m /= p; }
        if (m > 1) S *= (double)(m - 1) / (m - 2);
        long double R = 0, D = 0, Lh = 0;
        for (long i = 0; i + j < N; i++) {
            R += f[i] * f[i + j];
            D += f[i] * f[i] * f[i + j] * f[i + j];
            Lh += ph[i] * fs[i + j] + ph[i + j] * fs[i];
        }
        long double E = R - S * (X - h), Q = E - Lh;
        sE2 += E * E; sL2 += Lh * Lh; sLE += Lh * E; sQ2 += Q * Q; sD += D;
    }
    printf("psi %.10Lf npr %ld\nE2 %.12Le\nL2 %.12Le\nLE %.12Le\nQ2 %.12Le\nD  %.12Le\n", psi, npr, sE2, sL2, sLE, sQ2, sD);
    return 0;
}
