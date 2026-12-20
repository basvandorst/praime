#include <stdio.h>
#include <stdlib.h>
#include <math.h>
int main(int argc, char **argv)
{
    long X = atol(argv[1]), z0 = atol(argv[2]); double q = atof(argv[3]); long R = atol(argv[4]);
    long N = X / 2; long pr[64]; int np = 0;
    for (long p = 3; p <= z0; p += 2) { int c = 0; for (long t = 3; t * t <= p; t += 2) if (p % t == 0) c = 1; if (!c) pr[np++] = p; }
    double w0 = 2; for (int i = 0; i < np; i++) w0 *= (double)pr[i] / (pr[i] - 1);
    double *S = malloc(N * sizeof(double)), *fs = malloc(N * sizeof(double)), *f = malloc(N * sizeof(double));
    for (long j = 1; j < N; j++) { double s = 2; for (int i = 0; i < np; i++) { long l = pr[i]; s *= (j % l == 0) ? (double)l / (l - 1) : (double)l * (l - 2) / ((double)(l - 1) * (l - 1)); } S[j] = s; }
    for (long k = 0; k < N; k++) { int ok = 1; for (int i = 0; i < np; i++) if ((2 * k + 1) % pr[i] == 0) ok = 0; fs[k] = ok ? w0 : 0; }
    double Dn = 0, T3 = 0, off = 0;
    for (long j = 1; j < N; j++) {
        double M = 0;
        for (long k = 0; k + j < N; k++) { M += fs[k] * fs[k + j]; Dn += fs[k] * fs[k] * fs[k + j] * fs[k + j]; if (k + 2 * j < N) T3 += 2 * fs[k] * fs[k + j] * fs[k + j] * fs[k + 2 * j]; }
        double e = M - S[j] * (X - 2 * j); off += e * e;
    }
    double closed = (1 / (q * q) - 1) * Dn + (1 / q - 1) * T3 + off;
    unsigned long long rs = 88172645463325252ULL; long double sum = 0, sum2 = 0;
    for (long r = 0; r < R; r++) {
        for (long k = 0; k < N; k++) { rs ^= rs << 13; rs ^= rs >> 7; rs ^= rs << 17; f[k] = ((rs >> 11) * (1.0 / 9007199254740992.0) < q) ? fs[k] / q : 0; }
        double tot = 0;
        for (long j = 1; j < N; j++) { double Rr = 0; for (long k = 0; k + j < N; k++) Rr += f[k] * f[k + j]; double e = Rr - S[j] * (X - 2 * j); tot += e * e; }
        sum += tot; sum2 += (long double)tot * tot;
    }
    double m = sum / R, se = sqrt((sum2 / R - (long double)m * m) / R);
    printf("x %ld z0 %ld q %.3f: closed form %.6e  simulated mean %.6e +- %.2e  (diff %+.2f se); D# %.4e T3# %.4e offset %.4e\n", X, z0, q, closed, m, se, (m - closed) / se, Dn, T3, off);
    return 0;
}
