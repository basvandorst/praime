#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

typedef double tab_t;

static double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;
static long ZT = 0;
static double WZ = 0, F5A = 3.0, F5B = 2.0;
#define INZ(p) (ZT == 0 || (p) <= ZT)
enum { NF = 6, NS = 32, DEG = 4, NPR = 3, NFOLD = 8, NG = 4 + (DEG + 1) * (NPR + 1) };
static const long PR[NPR] = {3, 5, 7};

static unsigned char *cbits;
static int pos30[30];
static inline int comp(long n)
{
    if (n < 2) return 1;
    if (n % 2 == 0) return n != 2;
    return cbits[n >> 4] >> ((n >> 1) & 7) & 1;
}
static long X, N2, half;
static tab_t *A, *B;
static double C4p, C3p;
static long *small_primes;
static long nsmall;
static unsigned long long rng = 88172645463325252ULL;
static long double Ptot2[NS][NG], Pn3[NS], Ps2w[NS], Ps2w2[NS], Psw[NS], Pex[NS];

static int stratum_of(long j)
{
    long s = (j - 1) * NS / half;
    if (s >= NS) s = NS - 1;
    while (s + 1 < NS && j >= 1 + half * (s + 1) / NS) s++;
    while (s > 0 && j < 1 + half * s / NS) s--;
    return (int)s;
}

static unsigned long long xr(void)
{
    rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
    return rng;
}

static long double e1_tail(long double z)
{
    return expl(-z) / z * (1 - 1 / z + 2 / (z * z) - 6 / (z * z * z) + 24 / (z * z * z * z));
}

static void build(void)
{
    N2 = X / 2 + 1;
    cbits = calloc(N2 / 16 + 2, 1);
    for (long p = 3; p * p <= N2; p += 2) {
        if (comp(p)) continue;
        for (long q = p * p; q <= N2; q += 2 * p) cbits[q >> 4] |= 1 << ((q >> 1) & 7);
    }
    int r30[8] = {1, 7, 11, 13, 17, 19, 23, 29};
    for (int i = 0; i < 30; i++) pos30[i] = -1;
    for (int i = 0; i < 8; i++) pos30[r30[i]] = i;
    long double l4 = 0, l3 = 0;
    for (long p = 5; p <= N2; p++) {
        if (comp(p)) continue;
        if (!INZ(p)) break;
        long double u = 1.0L / p;
        l4 += logl(1 - 4 * u) - 4 * logl(1 - u);
        l3 += logl(1 - 3 * u) - 3 * logl(1 - u);
    }
    long double P = N2, z = logl(P);
    if (ZT == 0) {
    l4 += -6 * e1_tail(z) - 20.0L / (2 * P * P * z);
    l3 += -3 * e1_tail(z) - 8.0L / (2 * P * P * z);
    } else {
        long double t2 = 2, wz = 2;
        for (long p = 3; p <= ZT; p += 2) {
            int c = 0;
            for (long q = 3; q * q <= p; q += 2) if (p % q == 0) { c = 1; break; }
            if (c) continue;
            t2 *= (long double)p * (p - 2) / ((long double)(p - 1) * (p - 1));
            wz *= (long double)p / (p - 1);
        }
        TWO_C2 = (double)t2; WZ = (double)wz;
    }
    C4p = expl(l4);
    C3p = expl(l3);
    long NC = (N2 / 30 + 2) * 8;
    A = malloc(NC * sizeof(tab_t));
    B = malloc(NC * sizeof(tab_t));
    for (long i = 0; i < NC; i++) { A[i] = 1; B[i] = 1; }
    int gaps[8] = {6, 4, 2, 4, 2, 4, 6, 2};
    for (long p = 7; p < N2; p += 2) {
        if (comp(p)) continue;
        if (!INZ(p)) break;
        double a = (double)(p - 2) / (p - 4), b = (double)(p - 3) / (p - 4);
        int g = 0;
        for (long t = 1; p * t < N2; t += gaps[g], g = (g + 1) & 7) {
            long m = p * t;
            long id = (m / 30) * 8 + pos30[m % 30];
            A[id] *= a; B[id] *= b;
        }
    }
    long lim = (long)sqrt((double)N2) + 2;
    small_primes = malloc(lim * sizeof(long));
    nsmall = 0;
    for (long p = 3; p <= lim; p += 2) if (!comp(p)) small_primes[nsmall++] = p;
}

static int factor_odd(long m, long *ps)
{
    int n = 0;
    while (m % 2 == 0) m /= 2;
    for (long p = 3; p * p <= m; p += 2) {
        if (m % p) continue;
        ps[n++] = p;
        while (m % p == 0) m /= p;
    }
    if (m > 1) ps[n++] = m;
    return n;
}

static double S_of(long j)
{
    long ps[32];
    int n = factor_odd(j, ps);
    double s = TWO_C2;
    for (int i = 0; i < n; i++) if (INZ(ps[i])) s *= (double)(ps[i] - 1) / (ps[i] - 2);
    return s;
}

static double featF(long j)
{
    long ps[32];
    int n = factor_odd(j, ps);
    double f = 0;
    for (int i = 0; i < n; i++) if (INZ(ps[i])) f += log((double)ps[i]) * ps[i] / ((double)(ps[i] - 1) * (ps[i] - 1));
    return f;
}

static void features(long j, double F, double *g)
{
    double Y = (double)(X - 2 * j), L = log(Y);
    g[0] = 1; g[1] = L; g[2] = L * L; g[3] = Y / X; g[4] = F; g[5] = (j % 3 == 0) ? 1 : 0;
}


static void features2(long j, double F, double *g)
{
    double Y = (double)(X - 2 * j), L = log(Y), u = 2 * Y / X - 1;
    double P[DEG + 1];
    P[0] = 1; P[1] = u;
    for (int d = 2; d <= DEG; d++) P[d] = ((2 * d - 1) * u * P[d - 1] - (d - 1) * P[d - 2]) / d;
    int n = 0;
    g[n++] = L; g[n++] = L * L; g[n++] = F; g[n++] = F * L;
    for (int d = 0; d <= DEG; d++) g[n++] = P[d];
    for (int i = 0; i < NPR; i++) {
        double ind = j % PR[i] == 0 ? 1 : 0;
        for (int d = 0; d <= DEG; d++) g[n++] = ind * P[d];
    }
}

static double f3w(long j, long r)
{
    long a = (2 * j) % 3, b = (2 * r) % 3;
    int seen[3] = {0, 0, 0};
    seen[0] = 1; seen[a] = 1; seen[b] = 1; seen[(a + b) % 3] = 1;
    int nu = seen[0] + seen[1] + seen[2];
    if (nu == 1) return 27.0 / 8;
    if (nu == 2) return 27.0 / 16;
    return 0.0;
}

static inline double tabv(const tab_t *T, double f5, long n)
{
    n >>= __builtin_ctzl(n);
    while (n % 3 == 0) n /= 3;
    double v = 1;
    if (n % 5 == 0) { v = f5; do n /= 5; while (n % 5 == 0); }
    return v * T[(n / 30) * 8 + pos30[n % 30]];
}

static long double strided(long j, long k0, long step, long kmax, long Y)
{
    long double total = 0;
    double acc = 0;
    long cnt = 0;
    for (long k = k0; k < kmax; k += step) {
        if (k == j) continue;
        long dm = k > j ? k - j : j - k;
        acc += tabv(A, F5A, k) * tabv(B, F5B, k + j) * tabv(B, F5B, dm) * (double)(Y - 2 * k);
        if (++cnt == 4096) { total += acc; acc = 0; cnt = 0; }
    }
    return total + acc;
}

static long double row(long j)
{
    long Y = X - 2 * j;
    long kmax = (Y + 1) / 2;
    long ps[32];
    int n = factor_odd(j, ps), m = 0;
    long q[32];
    double cm1[32];
    for (int i = 0; i < n; i++) {
        long p = ps[i];
        if (p < 5 || !INZ(p)) continue;
        q[m] = p;
        cm1[m] = (double)(p - 1) * (p - 4) * (p - 4) * (p - 4) / ((double)(p - 2) * (p - 2) * (p - 3) * (p - 3)) - 1;
        m++;
    }
    long double s = 0;
    for (long mask = 0; mask < (1L << m); mask++) {
        long e = 1;
        double coef = 1;
        for (int i = 0; i < m; i++) if (mask >> i & 1) { e *= q[i]; coef *= cm1[i]; }
        if (e >= kmax) continue;
        for (long r = 0; r < 3; r++) {
            double w3 = f3w(j, r);
            if (w3 == 0) continue;
            long k0 = e;
            while (k0 % 3 != r) k0 += e;
            s += (long double)coef * w3 * strided(j, k0, 3 * e, kmax, Y);
        }
    }
    s *= 2.0L * 8.0L * C4p * (long double)tabv(A, F5A, j);
    long double sw = S_of(j) * (long double)Y;
    return s - sw * sw;
}

static void population(long double *tot, long double *tot2, long double *s2w2, long double *sw, long double *s2w, long double *n3)
{
    long SEG = 1 << 18;
    long *rem = malloc(SEG * sizeof(long));
    double *sv = malloc(SEG * sizeof(double)), *fv = malloc(SEG * sizeof(double)), *s3v = malloc(SEG * sizeof(double));
    for (int k = 0; k < NF; k++) tot[k] = 0;
    for (int k = 0; k < NG; k++) tot2[k] = 0;
    *s2w2 = *sw = *s2w = *n3 = 0;
    for (long lo = 1; lo <= half; lo += SEG) {
        long hi = lo + SEG > half + 1 ? half + 1 : lo + SEG;
        for (long j = lo; j < hi; j++) {
            long m = j;
            while (m % 2 == 0) m /= 2;
            rem[j - lo] = m; sv[j - lo] = TWO_C2; fv[j - lo] = 0; s3v[j - lo] = 9.0 * C3p;
        }
        for (long t = 0; t < nsmall; t++) {
            long p = small_primes[t];
            if (!INZ(p)) break;
            double fs = (double)(p - 1) / (p - 2), ff = log((double)p) * p / ((double)(p - 1) * (p - 1));
            double f3 = p >= 5 ? (double)(p - 1) / (p - 3) : 1.0;
            for (long j = ((lo + p - 1) / p) * p; j < hi; j += p) {
                long i = j - lo;
                while (rem[i] % p == 0) rem[i] /= p;
                sv[i] *= fs; fv[i] += ff; s3v[i] *= f3;
            }
        }
        for (long j = lo; j < hi; j++) {
            long i = j - lo;
            if (rem[i] > 1 && INZ(rem[i])) {
                long p = rem[i];
                sv[i] *= (double)(p - 1) / (p - 2);
                fv[i] += log((double)p) * p / ((double)(p - 1) * (p - 1));
                s3v[i] *= (double)(p - 1) / (p - 3);
            }
            long Y = X - 2 * j;
            long double S = sv[i], v = S * S * (long double)Y;
            double g[NF];
            features(j, fv[i], g);
            for (int k = 0; k < NF; k++) tot[k] += v * g[k];
            double g2[NG];
            features2(j, fv[i], g2);
            int st = stratum_of(j);
            for (int k = 0; k < NG; k++) { tot2[k] += v * g2[k]; Ptot2[st][k] += v * g2[k]; }
            long double t = S * (long double)Y;
            *s2w2 += t * t; *sw += t; *s2w += v;
            Ps2w2[st] += t * t; Psw[st] += t; Ps2w[st] += v;
            long h = 2 * j;
            if (h % 3 == 0 && X - 2 * h >= 1) {
                long double tn = (ZT && !getenv("LOGW")) ? 2 * (long double)s3v[i] * WZ * (long double)(X - 2 * h) : 2 * (long double)s3v[i] * (lgammal((long double)(X - h + 1)) - lgammal((long double)(h + 1)));
                *n3 += tn; Pn3[st] += tn;
            }
        }
    }
    free(rem); free(sv); free(fv); free(s3v);
}

static int solveg(int n, double *M, double *b, double *x)
{
    double a[NG][NG + 1], sc[NG];
    for (int i = 0; i < n; i++) sc[i] = sqrt(M[i * n + i]) + 1e-300;
    for (int i = 0; i < n; i++) { for (int k = 0; k < n; k++) a[i][k] = M[i * n + k] / (sc[i] * sc[k]); a[i][n] = b[i] / sc[i]; }
    for (int i = 0; i < n; i++) {
        int piv = i;
        for (int r = i + 1; r < n; r++) if (fabs(a[r][i]) > fabs(a[piv][i])) piv = r;
        for (int k = 0; k <= n; k++) { double t = a[i][k]; a[i][k] = a[piv][k]; a[piv][k] = t; }
        if (a[i][i] == 0) return 0;
        for (int r = 0; r < n; r++) {
            if (r == i) continue;
            double f = a[r][i] / a[i][i];
            for (int k = i; k <= n; k++) a[r][k] -= f * a[i][k];
        }
    }
    for (int i = 0; i < n; i++) x[i] = a[i][n] / a[i][i] / sc[i];
    return 1;
}

static void fitw(long n, long fold, double *rv, double *vv, double *g2v, double *beta)
{
    static double M[NG * NG], b[NG];
    memset(M, 0, sizeof M); memset(b, 0, sizeof b);
    for (long i = 0; i < n; i++) {
        if (fold >= 0 && i % NFOLD == fold) continue;
        double *g = g2v + i * NG;
        for (int a = 0; a < NG; a++) {
            double xa = vv[i] * g[a];
            b[a] += xa * rv[i];
            for (int c = 0; c < NG; c++) M[a * NG + c] += xa * vv[i] * g[c];
        }
    }
    solveg(NG, M, b, beta);
}

static void greg(long n, long per, long *Ns, long fold, double *rv, double *vv, double *g2v, double *beta, long double *tot2, long double *est, long double *var)
{
    long double model = 0, corr = 0, cv = 0;
    for (int k = 0; k < NG; k++) model += beta[k] * tot2[k];
    for (int s = 0; s < NS; s++) {
        long double se = 0, see = 0;
        long m = 0;
        for (long i = s * per; i < (s + 1) * per; i++) {
            double pred = 0, *g = g2v + i * NG;
            for (int k = 0; k < NG; k++) pred += beta[k] * g[k];
            long double e = rv[i] - vv[i] * pred;
            se += e; see += e * e; m++;
        }
        long double mean = se / m, v = (see - m * mean * mean) / (m - 1);
        corr += Ns[s] * mean;
        cv += (long double)Ns[s] * Ns[s] * v / m;
    }
    *est = model + corr;
    *var = cv;
}

static void crossfit(long n, long per, long *Ns, double *rv, double *vv, double *g2v, long double *tot2, long double *est, long double *var)
{
    static double bf[NFOLD][NG];
    long double model = 0;
    for (int f = 0; f < NFOLD; f++) {
        fitw(n, f, rv, vv, g2v, bf[f]);
        for (int k = 0; k < NG; k++) model += bf[f][k] * tot2[k];
    }
    model /= NFOLD;
    double bavg[NG];
    for (int k = 0; k < NG; k++) { bavg[k] = 0; for (int f = 0; f < NFOLD; f++) bavg[k] += bf[f][k]; bavg[k] /= NFOLD; }
    long double corr = 0, cv = 0;
    for (int s = 0; s < NS; s++) {
        long double se = 0, see = 0;
        long m = 0;
        for (long i = s * per; i < (s + 1) * per; i++) {
            double pred = 0, *g = g2v + i * NG, *b = bf[i % NFOLD];
            for (int k = 0; k < NG; k++) pred += b[k] * g[k];
            long double e = rv[i] - vv[i] * pred;
            se += e; see += e * e; m++;
        }
        long double mean = se / m, v = (see - m * mean * mean) / (m - 1);
        corr += Ns[s] * mean;
        cv += (long double)Ns[s] * Ns[s] * v / m;
        long double ms = 0;
        for (int k = 0; k < NG; k++) ms += bavg[k] * Ptot2[s][k];
        printf("band %d %ld %.12Le %.6Le %.12Le %.12Le %.12Le %.12Le\n", s, Ns[s], ms + Ns[s] * mean, sqrtl((long double)Ns[s] * Ns[s] * v / m), Pn3[s], Ps2w[s], Ps2w2[s], Psw[s]);
    }
    *est = model + corr;
    *var = cv;
}

static int solve(double M[NF][NF], double *b, double *x)
{
    double a[NF][NF + 1];
    for (int i = 0; i < NF; i++) { for (int k = 0; k < NF; k++) a[i][k] = M[i][k]; a[i][NF] = b[i]; }
    for (int i = 0; i < NF; i++) {
        int piv = i;
        for (int r = i + 1; r < NF; r++) if (fabs(a[r][i]) > fabs(a[piv][i])) piv = r;
        for (int k = 0; k <= NF; k++) { double t = a[i][k]; a[i][k] = a[piv][k]; a[piv][k] = t; }
        if (a[i][i] == 0) return 0;
        for (int r = 0; r < NF; r++) {
            if (r == i) continue;
            double f = a[r][i] / a[i][i];
            for (int k = i; k <= NF; k++) a[r][k] -= f * a[i][k];
        }
    }
    for (int i = 0; i < NF; i++) x[i] = a[i][NF] / a[i][i];
    return 1;
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: hl17 x samples [seed]\n"); return 1; }
    X = atol(argv[1]);
    long K = atol(argv[2]);
    if (argc > 3) {
        unsigned long long z = strtoull(argv[3], 0, 10) + 0x9E3779B97F4A7C15ULL;
        z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
        z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
        rng = (z ^ (z >> 31)) | 1;
        for (int i = 0; i < 64; i++) xr();
    }
    half = X / 2 - 1;
    if (getenv("ZT")) ZT = atol(getenv("ZT"));
    if (ZT && ZT < 7) { fprintf(stderr, "ZT must be 0 or >= 7\n"); return 1; }
    build();
    if (ZT) printf("z %ld\nw %.15f\ntwoC2z %.15f\n", ZT, WZ, TWO_C2);
    long double tot[NF], tot2[NG], s2w2, sw, s2w, n3;
    population(tot, tot2, &s2w2, &sw, &s2w, &n3);
    printf("x %ld\nC4p %.15f\nC3p %.15f\n", X, C4p, C3p);
    printf("sumS2W2 %.12Le\nsumSW %.12Le\nsumS2W %.12Le\nn3x2_hl %.12Le\n", s2w2, sw, s2w, n3);
    if (K <= 0) {
        long double d4 = 0;
        for (long j = 1; j <= half; j++) { long double r = row(j); d4 += r; Pex[stratum_of(j)] += r; }
        printf("d4_exact %.12Le\n", d4);
        for (int st = 0; st < NS; st++) printf("bandex %d %.12Le %.12Le %.12Le %.12Le %.12Le\n", st, Pex[st], Pn3[st], Ps2w[st], Ps2w2[st], Psw[st]);
        return 0;
    }
    long per = K / NS;
    long n = per * NS;
    long *js = malloc(n * sizeof(long));
    double *rv = malloc(n * sizeof(double)), *vv = malloc(n * sizeof(double)), *gv = malloc(n * NF * sizeof(double)), *g2v = malloc(n * NG * sizeof(double));
    long double strat = 0, stratvar = 0;
    long Ns[NS];
    for (int s = 0; s < NS; s++) {
        long lo = 1 + half * s / NS, hi = 1 + half * (s + 1) / NS;
        Ns[s] = hi - lo;
        long double sr = 0, srr = 0;
        for (long i = 0; i < per; i++) {
            long idx = s * per + i;
            long j = lo + (long)(xr() % (unsigned long long)(hi - lo));
            js[idx] = j;
            double r = (double)row(j);
            double S = S_of(j);
            rv[idx] = r;
            vv[idx] = S * S * (double)(X - 2 * j);
            double Fj = featF(j);
            features(j, Fj, gv + idx * NF);
            features2(j, Fj, g2v + idx * NG);
            sr += r; srr += (long double)r * r;
        }
        long double mean = sr / per, var = (srr - per * mean * mean) / (per - 1);
        strat += Ns[s] * mean;
        stratvar += (long double)Ns[s] * Ns[s] * var / per;
        fprintf(stderr, "stratum %d done\n", s);
    }
    double M[NF][NF], b[NF], beta[NF];
    memset(M, 0, sizeof M); memset(b, 0, sizeof b);
    for (long i = 0; i < n; i++) {
        double y = rv[i] / vv[i], *g = gv + i * NF;
        for (int a = 0; a < NF; a++) { b[a] += g[a] * y; for (int c = 0; c < NF; c++) M[a][c] += g[a] * g[c]; }
    }
    solve(M, b, beta);
    long double model = 0;
    for (int k = 0; k < NF; k++) model += beta[k] * tot[k];
    long double corr = 0, corrvar = 0, ssr = 0;
    for (int s = 0; s < NS; s++) {
        long double se = 0, see = 0;
        for (long i = s * per; i < (s + 1) * per; i++) {
            double pred = 0, *g = gv + i * NF;
            for (int k = 0; k < NF; k++) pred += beta[k] * g[k];
            long double e = rv[i] - vv[i] * pred;
            se += e; see += e * e;
            ssr += (long double)(rv[i] / vv[i] - pred) * (rv[i] / vv[i] - pred);
        }
        long double mean = se / per, var = (see - per * mean * mean) / (per - 1);
        corr += Ns[s] * mean;
        corrvar += (long double)Ns[s] * Ns[s] * var / per;
    }
    printf("beta");
    for (int k = 0; k < NF; k++) printf(" %.6f", beta[k]);
    printf("\nresid_sd %.4Lf\n", sqrtl(ssr / n));
    printf("d4_strat %.12Le\nd4_strat_se %.6Le\n", strat, sqrtl(stratvar));
    printf("d4_model %.12Le\nd4_corr %.12Le\n", model, corr);
    printf("d4_est %.12Le\nd4_se %.6Le\n", model + corr, sqrtl(corrvar));
    double b2[NG];
    long double gest, gvar, cest, cvar;
    fitw(n, -1, rv, vv, g2v, b2);
    greg(n, per, Ns, -1, rv, vv, g2v, b2, tot2, &gest, &gvar);
    crossfit(n, per, Ns, rv, vv, g2v, tot2, &cest, &cvar);
    printf("d4w_est %.12Le\nd4w_se %.6Le\n", gest, sqrtl(gvar * n / (n - NG)));
    printf("d4cf_est %.12Le\nd4cf_se %.6Le\n", cest, sqrtl(cvar));
    if (getenv("DUMP")) {
        FILE *f = fopen(getenv("DUMP"), "w");
        for (long i = 0; i < n; i++) fprintf(f, "%ld %.9e %.9e\n", js[i], rv[i], vv[i]);
        fclose(f);
    }
    return 0;
}
