#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const long double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682L;
static const long double RHOINF = 0.396880363836864021112161774610L;

int main(int argc, char **argv)
{
    long X = atol(argv[1]);
    long Y0 = 0;
    long lim = X / 2 + 2;
    unsigned char *comp = calloc(lim + 1, 1);
    for (long p = 2; p * p <= lim; p++) if (!comp[p]) for (long q = p * p; q <= lim; q += p) comp[q] = 1;
    long SEG = 1L << 21;
    long double *f = malloc(SEG * sizeof(long double));
    for (int a = 2; a < argc; a++) {
        long j = atol(argv[a]);
        long Y = X - 2 * j, kmax = (Y + 1) / 2;
        long m = j;
        while (m % 2 == 0) m /= 2;
        long double S = TWO_C2, B0 = RHOINF;
        for (long p = 3; p <= m; p++) {
            if (comp[p] || m % p) continue;
            S *= (long double)(p - 1) / (p - 2);
            if (p >= 5) B0 *= (long double)(p - 2) * (p - 2) * (p - 2) / ((long double)(p - 1) * (p - 1) * (p - 4));
            while (m % p == 0) m /= p;
            if (m == 1) break;
        }
        int three = j % 3 == 0;
        long double total = 0;
        long pmax = kmax + j;
        for (long lo = 1; lo < kmax; lo += SEG) {
            long hi = lo + SEG < kmax ? lo + SEG : kmax;
            for (long k = lo; k < hi; k++) {
                long double r3;
                if (three) r3 = k % 3 == 0 ? 1.5L : 0.75L;
                else r3 = k % 3 == 0 ? 3.0L : 0.0L;
                f[k - lo] = r3 * B0;
            }
            for (long p = 5; p <= pmax; p++) {
                if (comp[p]) continue;
                if (j % p == 0) {
                    long double c = (long double)(p - 1) / (p - 2);
                    for (long k = ((lo + p - 1) / p) * p; k < hi; k += p) f[k - lo] *= c;
                    continue;
                }
                long double c0 = (long double)(p - 2) / (p - 4), c1 = (long double)(p - 3) / (p - 4);
                long jr = j % p;
                long r[3] = {0, jr, (p - jr) % p};
                for (int t = 0; t < 3; t++) {
                    long start = lo + ((r[t] - lo % p) % p + p) % p;
                    long double c = t == 0 ? c0 : c1;
                    for (long k = start; k < hi; k += p) f[k - lo] *= c;
                }
            }
            for (long k = lo; k < hi; k++) {
                if (k == j) continue;
                total += f[k - lo] * (long double)(Y - 2 * k);
            }
        }
        long double row = S * S * (4 * total - (long double)Y * Y);
        printf("j %ld row %.15Le S2Y2 %.6Le\n", j, row, S * S * (long double)Y * Y);
        fflush(stdout);
    }
    (void)Y0;
    return 0;
}
