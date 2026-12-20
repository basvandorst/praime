#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;

static unsigned char *comp;
static long LIM;

static void sieve(long lim)
{
    LIM = lim;
    comp = calloc(lim + 1, 1);
    comp[0] = comp[1] = 1;
    for (long p = 2; p * p <= lim; p++) {
        if (comp[p]) continue;
        for (long q = p * p; q <= lim; q += p) comp[q] = 1;
    }
}

static double C4p, C3p;

static void constants(void)
{
    long double l4 = 0, l3 = 0;
    for (long p = 5; p <= LIM; p++) {
        if (comp[p]) continue;
        long double u = 1.0L / p;
        l4 += logl(1 - 4 * u) - 4 * logl(1 - u);
        l3 += logl(1 - 3 * u) - 3 * logl(1 - u);
    }
    long double P = LIM;
    l4 += -6.0L / (P * logl(P));
    l3 += -3.0L / (P * logl(P));
    C4p = expl(l4);
    C3p = expl(l3);
}

static float *Atab, *Btab, *Ctab;
static double *Stab;
static long X, H2;
static unsigned long long rng = 88172645463325252ULL;

static unsigned long long xr(void)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return rng;
}

static void tables(void)
{
    H2 = X / 2 + 1;
    Atab = malloc(H2 * sizeof(float));
    Btab = malloc(H2 * sizeof(float));
    Ctab = malloc(H2 * sizeof(float));
    Stab = malloc(H2 * sizeof(double));
    for (long i = 0; i < H2; i++) { Atab[i] = 1; Btab[i] = 1; Ctab[i] = 1; Stab[i] = TWO_C2; }
    for (long p = 3; p < H2; p += 2) {
        if (comp[p]) continue;
        double s = (double)(p - 1) / (p - 2);
        for (long j = p; j < H2; j += p) Stab[j] *= s;
        if (p < 5) continue;
        double a = (double)(p - 2) / (p - 4), b = (double)(p - 3) / (p - 4);
        double c = (double)(p - 1) * (p - 4) * (p - 4) * (p - 4) / ((double)(p - 2) * (p - 2) * (p - 3) * (p - 3));
        for (long j = p; j < H2; j += p) { Atab[j] *= a; Btab[j] *= b; Ctab[j] *= c; }
    }
}

static long gcdl(long a, long b)
{
    while (b) { long t = a % b; a = b; b = t; }
    return a;
}

static double f3(long j, long k)
{
    long a = (2 * j) % 3, b = (2 * k) % 3;
    int seen[3] = {0, 0, 0};
    seen[0] = 1; seen[a] = 1; seen[b] = 1; seen[(a + b) % 3] = 1;
    int nu = seen[0] + seen[1] + seen[2];
    if (nu == 1) return 27.0 / 8;
    if (nu == 2) return 27.0 / 16;
    return 0.0;
}

static long double W1row;

static long double row(long j)
{
    long Y = X - 2 * j;
    long double s = 0, s1 = 0;
    double aj = Atab[j];
    for (long k = 1; 2 * k < Y; k++) {
        if (k == j) continue;
        double v = f3(j, k);
        if (v == 0) continue;
        long dm = k > j ? k - j : j - k;
        v *= aj * Atab[k] * Btab[k + j] * Btab[dm];
        long g = gcdl(j, k);
        if (g > 1) v *= Ctab[g];
        s += v * (double)(Y - 2 * k);
        s1 += v;
    }
    s *= 2.0L * 8.0L * C4p;
    W1row = s1 * 2.0L * 8.0L * C4p;
    long double sw = Stab[j] * (long double)Y;
    return s - sw * sw;
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: hl4 x samples [seed]\n"); return 1; }
    X = atol(argv[1]);
    long K = atol(argv[2]);
    if (argc > 3) rng = strtoull(argv[3], 0, 10) * 2654435761ULL + 1;
    sieve(X > 20000000 ? X : 20000000);
    constants();
    tables();
    long double cn3[4] = {0, 0, 0, 0}, cw1[4] = {0, 0, 0, 0}, cww[4] = {0, 0, 0, 0};
    long double cr[4] = {0, 0, 0, 0}, cwr[4] = {0, 0, 0, 0}, crr[4] = {0, 0, 0, 0}, crw[4] = {0, 0, 0, 0}, cwwq[4] = {0, 0, 0, 0};
    long cnum[4] = {0, 0, 0, 0};
    long double s2w2 = 0, n3 = 0, sw = 0, s2w = 0, s2wl = 0;
    for (long j = 1; j < X / 2; j++) {
        long Y = X - 2 * j;
        long double t = Stab[j] * (long double)Y;
        s2w2 += t * t;
        sw += t;
        s2w += Stab[j] * Stab[j] * (long double)Y;
        int ci = ((2 * j) % 3 == 0) * 2 + ((2 * j) % 5 == 0);
        cw1[ci] += 2 * Stab[j] * Stab[j] * (long double)Y;
        cww[ci] += Stab[j] * Stab[j] * (long double)Y * logl((long double)Y + 2);
        s2wl += Stab[j] * Stab[j] * (long double)Y * logl((long double)Y);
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
            long double lg = lgammal((long double)(X - h + 1)) - lgammal((long double)(h + 1));
            n3 += s3 * lg;
            cn3[(h % 3 == 0) * 2 + (h % 5 == 0)] += 2 * s3 * lg;
        }
    }
    printf("x %ld\nC4p %.15f\nC3p %.15f\n", X, C4p, C3p);
    printf("sumS2W2 %.12Le\nsumSW %.12Le\nsumS2W %.12Le\nsumS2WlogW %.12Le\nn3x2_hl %.12Le\n", s2w2, sw, s2w, s2wl, 2 * n3);
    long half = X / 2 - 1;
    if (K <= 0 || K >= half) {
        long double d4 = 0, w1 = 0, bd[32], bn[32];
        memset(bd, 0, sizeof bd); memset(bn, 0, sizeof bn);
        for (long j = 1; j <= half; j++) {
            long double r = row(j);
            d4 += r;
            w1 += W1row;
            if (getenv("DUMP")) fprintf(stderr, "%ld %.6Le %.6Le\n", j, r, W1row);
            int b = (int)(2.0 * j * 32 / X); if (b > 31) b = 31;
            bd[b] += r;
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
                bn[b] += 2 * s3 * (lgammal((long double)(X - h + 1)) - lgammal((long double)(h + 1)));
            }
        }
        printf("d4_exact %.12Le\nw1_exact %.12Le\n", d4, w1);
        for (int b = 0; b < 32; b++) printf("hbin %d %.9Le %.9Le\n", b, bd[b], bn[b]);
        return 0;
    }
    int NS = 32;
    long double est = 0, var = 0, estw = 0, varw = 0;
    long per = K / NS;
    for (int s = 0; s < NS; s++) {
        long lo = 1 + half * s / NS, hi = 1 + half * (s + 1) / NS;
        long double wsum = 0;
        for (long j = lo; j < hi; j++) wsum += Stab[j] * Stab[j] * (long double)(X - 2 * j) * logl((long double)(X - 2 * j) + 2);
        long double sr = 0, sw2 = 0, rr[4096], ww[4096], r1[4096], v1[4096], s1r = 0, s1w = 0, wsum1 = 0;
        for (long j = lo; j < hi; j++) wsum1 += Stab[j] * Stab[j] * (long double)(X - 2 * j);
        for (long i = 0; i < per; i++) {
            long j = lo + (long)(xr() % (unsigned long long)(hi - lo));
            ww[i] = Stab[j] * Stab[j] * (long double)(X - 2 * j) * logl((long double)(X - 2 * j) + 2);
            rr[i] = row(j);
            int ci = ((2 * j) % 3 == 0) * 2 + ((2 * j) % 5 == 0);
            cr[ci] += rr[i]; cwr[ci] += ww[i]; crr[ci] += rr[i] * rr[i]; crw[ci] += rr[i] * ww[i]; cwwq[ci] += ww[i] * ww[i]; cnum[ci]++;
            sr += rr[i]; sw2 += ww[i];
            r1[i] = W1row; v1[i] = Stab[j] * Stab[j] * (long double)(X - 2 * j);
            if (getenv("DUMP")) fprintf(stderr, "%ld %.6Le %.6Le\n", j, rr[i], W1row);
            s1r += r1[i]; s1w += v1[i];
        }
        long double m = sr / sw2, vr = 0;
        for (long i = 0; i < per; i++) { long double t = rr[i] - m * ww[i]; vr += t * t; }
        vr = vr / (per - 1) / per / ((sw2 / per) * (sw2 / per));
        est += wsum * m;
        var += wsum * wsum * vr;
        long double m1 = s1r / s1w, vr1 = 0;
        for (long i = 0; i < per; i++) { long double t = r1[i] - m1 * v1[i]; vr1 += t * t; }
        vr1 = vr1 / (per - 1) / per / ((s1w / per) * (s1w / per));
        estw += wsum1 * m1;
        varw += wsum1 * wsum1 * vr1;
        printf("stratum %d %.9Le %.6Le\n", s, m, sqrtl(vr));
    }
    for (int c = 0; c < 4; c++) {
        long double m = cr[c] / cwr[c];
        long double n = cnum[c];
        long double v = (crr[c] - 2 * m * crw[c] + m * m * cwwq[c]) / (n - 1) / n / ((cwr[c] / n) * (cwr[c] / n));
        printf("class %d %.12Le %.6Le %.12Le %.12Le %ld\n", c, cww[c] * m, cww[c] * sqrtl(v), cn3[c], cw1[c], cnum[c]);
    }
    printf("d4_est %.12Le\nd4_se %.6Le\nw1_est %.12Le\nw1_se %.6Le\n", est, sqrtl(var), estw, sqrtl(varw));
    return 0;
}
