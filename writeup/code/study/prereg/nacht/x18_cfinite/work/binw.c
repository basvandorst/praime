#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;
int main(int argc, char **argv)
{
    long X = atol(argv[1]);
    double C3p = atof(argv[2]);
    long H = X / 2;
    double *S = malloc((H + 1) * sizeof(double));
    long *rem = malloc((H + 1) * sizeof(long));
    for (long j = 1; j <= H; j++) { long m = j; while (m % 2 == 0) m /= 2; rem[j] = m; S[j] = TWO_C2; }
    char *comp = calloc(H + 2, 1);
    for (long p = 3; p <= H; p += 2) {
        if (comp[p]) continue;
        for (long q = p * p; q <= H && p <= H / p; q += p) comp[q] = 1;
        double f = (double)(p - 1) / (p - 2);
        for (long j = p; j <= H; j += p) { S[j] *= f; while (rem[j] % p == 0) rem[j] /= p; }
    }
    long half = X / 2 - 1;
    int NS = 32;
    for (int s = 0; s < NS; s++) {
        long lo = 1 + half * s / NS, hi = 1 + half * (s + 1) / NS;
        long double ws = 0, s2w2 = 0, n3 = 0, s2 = 0;
        for (long j = lo; j < hi; j++) {
            long Y = X - 2 * j;
            ws += (long double)S[j] * S[j] * Y * logl((long double)Y + 2);
            s2w2 += (long double)S[j] * S[j] * Y * Y;
            s2 += (long double)S[j] * S[j];
            long h = 2 * j;
            if (h % 3 == 0 && X - 2 * h >= 1) {
                long double s3 = 9.0L * C3p;
                long m = j;
                while (m % 3 == 0) m /= 3;
                for (long p = 5; p * p <= m; p += 2) {
                    if (m % p) continue;
                    s3 *= (long double)(p - 1) / (p - 3);
                    while (m % p == 0) m /= p;
                }
                if (m > 1 && m != 3) s3 *= (long double)(m - 1) / (m - 3);
                n3 += 2 * s3 * (lgammal((long double)(X - h + 1)) - lgammal((long double)(h + 1)));
            }
        }
        printf("%d %.12Le %.12Le %.12Le %.12Le\n", s, ws, s2w2, n3, s2);
    }
    return 0;
}
