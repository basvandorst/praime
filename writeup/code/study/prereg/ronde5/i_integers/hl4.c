#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define KALL 0.396880363835437286
#define C2 0.6601618158468695739278121
#define C3P 0.635166354603435667

static int *pr;
static int npr;

static void make_primes(int64_t lim) {
    char *s = calloc(lim + 1, 1);
    pr = malloc(sizeof(int) * (lim + 10));
    npr = 0;
    for (int64_t i = 2; i <= lim; i++) {
        if (s[i]) continue;
        pr[npr++] = (int)i;
        for (int64_t j = i * i; j <= lim; j += i) s[j] = 1;
    }
    free(s);
}

static double alpha_p(double p) { double u = 1 / p; return (1 - 2 * u) / (1 - 4 * u); }
static double beta_p(double p) { double u = 1 / p; return (1 - 3 * u) / (1 - 4 * u); }

static void fill_ab(int64_t j0, int64_t j1, double *a, double *b, double *ls) {
    int64_t n = j1 - j0;
    for (int64_t i = 0; i < n; i++) { a[i] = 1; b[i] = 1; ls[i] = 0; }
    for (int t = 0; t < npr; t++) {
        int64_t p = pr[t];
        if (p * p >= j1) break;
        double lp = log((double)p);
        double al = p >= 5 ? alpha_p(p) : 1, be = p >= 5 ? beta_p(p) : 1;
        int64_t s = ((j0 + p - 1) / p) * p;
        for (int64_t j = s; j < j1; j += p) {
            int64_t i = j - j0;
            ls[i] += lp;
            a[i] *= al;
            b[i] *= be;
        }
        for (int64_t pk = p * p; pk < j1; pk *= p) {
            s = ((j0 + pk - 1) / pk) * pk;
            for (int64_t j = s; j < j1; j += pk) ls[j - j0] += lp;
            if (pk > j1 / p) break;
        }
    }
    for (int64_t i = 0; i < n; i++) {
        int64_t j = j0 + i;
        if (j < 2) continue;
        double r = log((double)j) - ls[i];
        if (r < 0.5) continue;
        double q = floor(exp(r) + 0.5);
        a[i] *= alpha_p(q);
        b[i] *= beta_p(q);
    }
}

static double S_of(int64_t h) {
    double s = 2 * C2;
    int64_t m = h;
    while (m % 2 == 0) m /= 2;
    for (int64_t p = 3; p * p <= m; p += 2) {
        if (m % p) continue;
        s *= (p - 1.0) / (p - 2.0);
        while (m % p == 0) m /= p;
    }
    if (m > 1) s *= (m - 1.0) / (m - 2.0);
    return s;
}

static double S3_of(int64_t h) {
    if (h % 3) return 0;
    double s = 4 * 2.25 * C3P;
    int64_t m = h;
    while (m % 2 == 0) m /= 2;
    while (m % 3 == 0) m /= 3;
    for (int64_t p = 5; p * p <= m; p += 2) {
        if (m % p) continue;
        double u = 1.0 / p;
        s *= (1 - u) * (1 - u) * (1 - u) / ((1 - 3 * u) * (1 - u) * (1 - u));
        while (m % p == 0) m /= p;
    }
    if (m > 1) { double u = 1.0 / m; s *= (1 - u) / (1 - 3 * u); }
    return s;
}

static const double GLX[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                              0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
static const double GLW[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                              0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

static double integ(double hi, int kind, double h, double k, double width) {
    if (hi <= 2) return 0;
    double u0 = log(2.0), u1 = log(hi);
    int np = (int)ceil((u1 - u0) / width);
    if (np < 1) np = 1;
    double du = (u1 - u0) / np, tot = 0;
    for (int i = 0; i < np; i++) {
        double c = u0 + (i + 0.5) * du;
        for (int g = 0; g < 8; g++) {
            double u = c + 0.5 * du * GLX[g];
            double t = exp(u);
            double f;
            if (kind == 0) f = 1 / (u * log(t + h));
            else if (kind == 1) f = 1 / (u * log(t + h) * log(t + k) * log(t + k + h));
            else f = 1 / (u * log(t + h) * log(t + 2 * h));
            tot += GLW[g] * 0.5 * du * t * f;
        }
    }
    return tot;
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: hl4 Kmax Hmax Dc B hfile xfile out\n"); return 1; }
    int64_t Kmax = atoll(argv[1]), Hmax = atoll(argv[2]), Dc = atoll(argv[3]), B = atoll(argv[4]);
    FILE *fh = fopen(argv[5], "r");
    int nh = 0, cap = 1024;
    int64_t *hs = malloc(sizeof(int64_t) * cap);
    long long tmp;
    while (fscanf(fh, "%lld", &tmp) == 1) {
        if (nh == cap) { cap *= 2; hs = realloc(hs, sizeof(int64_t) * cap); }
        hs[nh++] = tmp;
    }
    fclose(fh);
    FILE *fx = fopen(argv[6], "r");
    int nx = 0;
    double xs[64];
    int var[64];
    double xv;
    int vv;
    while (fscanf(fx, "%lf %d", &xv, &vv) == 2) { xs[nx] = xv; var[nx] = vv; nx++; }
    fclose(fx);
    int64_t ncell = Kmax / Dc + 1;
    double *m0 = calloc((size_t)nh * ncell, sizeof(double));
    double *m1 = calloc((size_t)nh * ncell, sizeof(double));
    if (!m0 || !m1) { fprintf(stderr, "alloc moments\n"); return 1; }
    make_primes((int64_t)sqrt((double)(Kmax + Hmax)) + 10);
    int maxpf = 8;
    double *c0 = malloc(sizeof(double) * nh * maxpf), *c1 = malloc(sizeof(double) * nh * maxpf);
    int64_t *pf = malloc(sizeof(int64_t) * nh * maxpf);
    int *npf = calloc(nh, sizeof(int));
    for (int t = 0; t < nh; t++) {
        int64_t m = hs[t];
        while (m % 2 == 0) m /= 2;
        while (m % 3 == 0) m /= 3;
        for (int64_t p = 5; p <= m; p += 2) {
            if (p * p > m) p = m;
            if (m % p) continue;
            double u = 1.0 / p;
            double lnot = (1 - 4 * u) / ((1 - 2 * u) * (1 - 2 * u));
            double ldiv0 = 1 / (1 - u), ldiv1 = (1 - 2 * u) / ((1 - u) * (1 - u));
            double al = alpha_p(p), be = beta_p(p);
            pf[t * maxpf + npf[t]] = p;
            c0[t * maxpf + npf[t]] = ldiv0 / (lnot * al * be * be);
            c1[t * maxpf + npf[t]] = ldiv1 / lnot;
            npf[t]++;
            while (m % p == 0) m /= p;
        }
    }
    if (B > Kmax + 1) B = Kmax + 1;
    int64_t span = B + 2 * Hmax + 2;
    if (span > Kmax + Hmax + 3) span = Kmax + Hmax + 3;
    double *a = malloc(sizeof(double) * span), *b = malloc(sizeof(double) * span);
    int64_t sub = 1 << 16;
    double *ls = malloc(sizeof(double) * sub);
    if (!a || !b || !ls) { fprintf(stderr, "alloc ab\n"); return 1; }
    for (int64_t k0 = 0; k0 <= Kmax; k0 += B) {
        int64_t k1 = k0 + B;
        if (k1 > Kmax + 1) k1 = Kmax + 1;
        int64_t j0 = k0 - Hmax;
        if (j0 < 0) j0 = 0;
        int64_t j1 = k1 + Hmax + 1;
        for (int64_t s0 = j0; s0 < j1; s0 += sub) {
            int64_t s1 = s0 + sub < j1 ? s0 + sub : j1;
            fill_ab(s0, s1, a + (s0 - j0), b + (s0 - j0), ls);
        }
        for (int t = 0; t < nh; t++) {
            int64_t h = hs[t];
            int h3 = (h % 3 == 0);
            int64_t step = h3 ? 2 : 6;
            int64_t kst = ((k0 + step - 1) / step) * step;
            if (kst < step) kst = step;
            double *M0 = m0 + (size_t)t * ncell, *M1 = m1 + (size_t)t * ncell;
            double base = KALL * 2 * (h3 ? 1 : 3);
            int q = npf[t];
            for (int64_t k = kst; k < k1; k += step) {
                if (k == h) continue;
                int64_t d = k > h ? k - h : h - k;
                double r = base * a[k - j0] * b[k + h - j0] * b[d - j0];
                if (h3) r *= (k % 3 == 0) ? 1.5 : 0.75;
                for (int i = 0; i < q; i++) r *= (k % pf[t * maxpf + i] == 0) ? c0[t * maxpf + i] : c1[t * maxpf + i];
                int64_t c = k / Dc;
                double kc = c * Dc + (Dc - 1) * 0.5;
                M0[c] += r;
                M1[c] += r * (k - kc);
            }
        }
        fprintf(stderr, "block %lld done\n", (long long)k0);
    }
    char fn[512];
    snprintf(fn, sizeof fn, "%s_pred.txt", argv[7]);
    FILE *fo = fopen(fn, "w");
    snprintf(fn, sizeof fn, "%s_G.txt", argv[7]);
    FILE *fg = fopen(fn, "w");
    fprintf(fo, "# h x variant S I M offdiag_over_M core_over_M threept_over_M S3\n");
    int NW = 1024;
    double *Wt = malloc(sizeof(double) * (NW + 1));
    for (int t = 0; t < nh; t++) {
        int64_t h = hs[t];
        double S = S_of(h), S3 = S3_of(h);
        double *M0 = m0 + (size_t)t * ncell, *M1 = m1 + (size_t)t * ncell;
        double G = 0;
        double nextK = 100;
        for (int64_t c = 0; c < ncell; c++) {
            int64_t lo = c * Dc, hi = (c + 1) * Dc - 1;
            if (lo < 1) lo = 1;
            if (hi > Kmax) hi = Kmax;
            if (hi < lo) continue;
            double n = (double)(hi - lo + 1) - ((h >= lo && h <= hi) ? 1 : 0);
            G += M0[c] - n;
            if ((double)hi >= nextK) { fprintf(fg, "%lld %lld %.17g %.17g\n", (long long)h, (long long)hi, G, S); nextK *= 1.2; }
        }
        for (int ix = 0; ix < nx; ix++) {
            double x = xs[ix];
            double U = var[ix] ? x - h : x;
            if (U - 2 < 2) continue;
            double I = integ(U, 0, h, 0, 0.25);
            double Kt = U - 2;
            for (int i = 0; i <= NW; i++) {
                double k = Kt * i / NW;
                Wt[i] = i == NW ? 0 : integ(U - k, 1, h, k, 0.5);
            }
            double dk = Kt / NW;
            double sum = 0;
            for (int64_t c = 0; c < ncell; c++) {
                int64_t lo = c * Dc, hi = (c + 1) * Dc - 1;
                if (lo < 1) lo = 1;
                if (hi > Kmax) hi = Kmax;
                if (hi < lo) continue;
                if ((double)lo > Kt) break;
                double kc = c * Dc + (Dc - 1) * 0.5;
                double n = 0, s1 = 0;
                n = (double)(hi - lo + 1);
                s1 = 0.5 * (double)(hi - lo + 1) * ((double)lo + (double)hi) - n * kc;
                if (h >= lo && h <= hi) { n -= 1; s1 -= (h - kc); }
                double z = kc / dk;
                int i = (int)floor(z);
                if (i > NW - 1) i = NW - 1;
                if (i < 0) i = 0;
                double f = z - i;
                double p0 = Wt[i], p1 = Wt[i + 1];
                double d0 = i > 0 ? (Wt[i + 1] - Wt[i - 1]) / 2 : (Wt[i + 1] - Wt[i]);
                double d1 = i + 2 <= NW ? (Wt[i + 2] - Wt[i]) / 2 : (Wt[i + 1] - Wt[i]);
                double f2 = f * f, f3 = f2 * f;
                double W = (2 * f3 - 3 * f2 + 1) * p0 + (f3 - 2 * f2 + f) * d0 + (-2 * f3 + 3 * f2) * p1 + (f3 - f2) * d1;
                double Wd = ((6 * f2 - 6 * f) * p0 + (3 * f2 - 4 * f + 1) * d0 + (-6 * f2 + 6 * f) * p1 + (3 * f2 - 2 * f) * d1) / dk;
                sum += (M0[c] - n) * W + (M1[c] - s1) * Wd;
            }
            double W0 = Wt[0];
            double Wh = h <= Kt ? integ(U - h, 1, h, (double)h, 0.5) : 0;
            double core = 2 * sum - W0 - 2 * Wh;
            double W3 = integ(U - h, 2, h, 0, 0.5);
            double M = S * I;
            double three = 2 * S3 * W3;
            fprintf(fo, "%lld %.0f %d %.17g %.17g %.17g %.10g %.10g %.10g %.10g\n", (long long)h, x, var[ix], S, I, M,
                    (S * S * core + three) / M, S * S * core / M, three / M, S3);
        }
        fflush(fo);
    }
    fclose(fo);
    fclose(fg);
    return 0;
}
