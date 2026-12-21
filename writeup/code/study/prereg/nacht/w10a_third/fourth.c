/* fourth.c (21 Dec 2026): within-group cumulants k1..k4 of the cumulative class counts T_n(a) mod a prime m of
   degree D over F_2[t] (groups a mod Q3, Q3 = product of the irreducibles of degree <= 3, as in third.c), and the
   empty-class counts E_n predicted by matching 2, 3 or 4 cumulants per group:
     M2  Bin(n,p)                               (k1, k2)          = binomial-matched, ST's within-group law
     M3  Bin(n,p) + Poi(l1)                     (k1, k2, k3)      = W10a's F2
     M4  Bin(n,p) + Poi(l1) ones + Poi(l2) twos (k1, k2, k3, k4)  = one step further
   Two passes. Pass 1 (no parameter file): per modulus  m D | k E_obs wk1 wk2 wk3 wk4 ...  (w = n-weighted within-group
   k-statistics). Pass 2 (file with lines "k rho eps3 eps4", pooled over moduli: rho = wk2/wk1, eps_r = (wk_r - bin_r)/wk1):
   per group g with observed mean lam_g the cumulants are k1 = lam, k2 = rho lam, k3 = bin3(lam,rho) + eps3 lam,
   k4 = bin4 + eps4 lam, and  m D | k E_obs E_M2 E_M3 E_M4 nfail4 ... is printed.
   Usage: fourth D J [step] [paramfile]      (needs 2^(D+J+1) bits for the sieve) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
typedef uint64_t u64; typedef uint32_t u32;
static int NMAX; static uint8_t *comp; static u32 *plist; static long nprimes, dstart[40];
static int deg(u64 x) { return 63 - __builtin_clzll(x); }
static u64 pmod(u64 a, u64 m) { int dm = deg(m); while (a && deg(a) >= dm) a ^= m << (deg(a) - dm); return a; }
static int is_comp(u64 x) { return (comp[x >> 3] >> (x & 7)) & 1; }
static void set_comp(u64 x) { comp[x >> 3] |= 1 << (x & 7); }
static int is_irr(u64 x) { return x >= 2 && !is_comp(x); }
static void sieve(void) {
    u64 size = 1ULL << (NMAX + 1); comp = calloc(size / 8, 1);
    for (int d = 1; d <= NMAX / 2; d++) for (u64 p = 1ULL << d; p < 2ULL << d; p++) {
        if (is_comp(p)) continue;
        for (int e = d; e <= NMAX - d; e++) { u64 prod = p << e; set_comp(prod);
            for (u64 i = 1; i < (1ULL << e); i++) { prod ^= p << __builtin_ctzll(i); set_comp(prod); } } }
    long total = 0;
    for (int n = 1; n <= NMAX; n++) for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!is_comp(x)) total++;
    plist = malloc(sizeof(u32) * total);
    for (int n = 1; n <= NMAX; n++) { dstart[n] = nprimes;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!is_comp(x)) plist[nprimes++] = (u32)x; }
    dstart[NMAX + 1] = nprimes;
}
/* binomial cumulants for real n */
static void bincum(double n, double p, double *b) { double q = 1 - p;
    b[0] = n * p; b[1] = n * p * q; b[2] = n * p * q * (1 - 2 * p); b[3] = n * p * q * (1 - 6 * p * q); }
/* M3: Bin + Poisson matched to k1..k3; returns P0 or -1 */
static double m3(double k1, double k2, double k3) {
    double A = k1 - k2; if (A <= 0) return -1;
    double p = 1 - (k2 - k3) / (2 * A); if (p <= 0 || p >= 1) return -1;
    double n = A / (p * p), l = k1 - n * p; if (l < 0) return -1;
    return pow(1 - p, n) * exp(-l);
}
/* M4: Bin(n,p) + Poi(l1) + 2*Poi(l2) matched to k1..k4: for given p solve the linear 3x3 for n,l1,l2 from k1..k3
   and return the residual of k4; bisect p on the residual sign over a grid. */
static int lin3(double p, const double *k, double *n, double *l1, double *l2) {
    double b[4]; bincum(1, p, b);
    /* rows: k_r = n b_r + l1 + 2^r l2, r = 1..3 */
    double M[3][4] = {{b[0], 1, 2, k[0]}, {b[1], 1, 4, k[1]}, {b[2], 1, 8, k[2]}};
    for (int c = 0; c < 3; c++) { int piv = c; for (int r = c + 1; r < 3; r++) if (fabs(M[r][c]) > fabs(M[piv][c])) piv = r;
        if (fabs(M[piv][c]) < 1e-14) return 0;
        if (piv != c) for (int j = 0; j < 4; j++) { double t = M[c][j]; M[c][j] = M[piv][j]; M[piv][j] = t; }
        for (int r = 0; r < 3; r++) if (r != c) { double f = M[r][c] / M[c][c]; for (int j = c; j < 4; j++) M[r][j] -= f * M[c][j]; } }
    *n = M[0][3] / M[0][0]; *l1 = M[1][3] / M[1][1]; *l2 = M[2][3] / M[2][2];
    return 1;
}
static double res4(double p, const double *k, double *n, double *l1, double *l2) {
    if (!lin3(p, k, n, l1, l2)) return NAN; double b[4]; bincum(*n, p, b); return b[3] + *l1 + 16 * *l2 - k[3];
}
static double m4(const double *k) {
    double n, l1, l2, best = -1; const int NG = 60; double pa = NAN, ra = NAN;
    for (int i = 1; i < NG; i++) { double p = (double)i / NG; double r = res4(p, k, &n, &l1, &l2);
        if (isnan(r)) { pa = NAN; continue; }
        if (!isnan(pa) && ((ra < 0) != (r < 0))) { double lo = pa, hi = p;
            for (int it = 0; it < 60; it++) { double mid = 0.5 * (lo + hi), rm = res4(mid, k, &n, &l1, &l2);
                if ((rm < 0) == (ra < 0)) lo = mid; else hi = mid; }
            res4(0.5 * (lo + hi), k, &n, &l1, &l2);
            if (n > 0 && l1 >= 0 && l2 >= 0) { double P0 = pow(1 - 0.5 * (lo + hi), n) * exp(-l1 - l2); best = P0; break; } }
        pa = p; ra = r; }
    return best;
}
int main(int argc, char **argv) {
    int D = atoi(argv[1]), J = atoi(argv[2]), step = argc > 3 ? atoi(argv[3]) : 1;
    double prho[64], pe3[64], pe4[64]; int havep = 0;
    if (argc > 4) { FILE *f = fopen(argv[4], "r"); int k; double r, e3, e4;
        while (fscanf(f, "%d %lf %lf %lf", &k, &r, &e3, &e4) == 4) { prho[k] = r; pe3[k] = e3; pe4[k] = e4; } fclose(f); havep = 1; }
    NMAX = D + J; sieve();
    u64 Q = 1; { u64 fac[] = {2, 3, 7, 11, 13}; for (int i = 0; i < 5; i++) { u64 r = 0, a = Q, b = fac[i];
        while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; } Q = r; } }
    u64 NR = 1ULL << D; int G = 1 << deg(Q);
    int *grp = malloc(sizeof(int) * NR); uint8_t *early = calloc(NR, 1);
    for (u64 a = 1; a < NR; a++) { grp[a] = (int)pmod(a, Q); early[a] = is_irr(a); }
    u32 *cum = malloc(sizeof(u32) * NR);
    double *g1 = calloc(G, 8), *g2 = calloc(G, 8), *g3 = calloc(G, 8), *g4 = calloc(G, 8); long *gn = calloc(G, 8), *ge = calloc(G, 8);
    int hb = NMAX + 1 - D; u32 *T = malloc(sizeof(u32) << hb); long idx = 0;
    for (u64 m = NR; m < 2 * NR; m++) {
        if (!is_irr(m)) continue; if (idx++ % step) continue;
        u64 base[40]; for (int b = 0; b < hb; b++) base[b] = pmod(1ULL << (D + b), m);
        T[0] = 0; for (u64 h = 1; h < (1ULL << hb); h++) T[h] = T[h & (h - 1)] ^ (u32)base[__builtin_ctzll(h)];
        memset(cum, 0, sizeof(u32) * NR);
        printf("%llu %d", (unsigned long long)m, D);
        for (int k = D; k <= NMAX; k++) {
            for (long i = dstart[k]; i < dstart[k + 1]; i++) { u64 P = plist[i]; cum[(u32)(P & (NR - 1)) ^ T[P >> D]]++; }
            for (int g = 0; g < G; g++) { g1[g] = g2[g] = g3[g] = g4[g] = 0; gn[g] = ge[g] = 0; }
            for (u64 a = 1; a < NR; a++) { if (early[a]) continue; int g = grp[a]; double y = cum[a];
                g1[g] += y; g2[g] += y * y; g3[g] += y * y * y; g4[g] += y * y * y * y; gn[g]++; if (!cum[a]) ge[g]++; }
            double Eo = 0, E2 = 0, E3 = 0, E4 = 0, wn = 0, w1 = 0, w2 = 0, w3 = 0, w4 = 0; long f4 = 0;
            for (int g = 0; g < G; g++) { double nn = gn[g]; if (nn < 4) continue;
                double mu = g1[g] / nn, a2 = g2[g] / nn, a3 = g3[g] / nn, a4 = g4[g] / nn;
                double m2 = a2 - mu * mu, m3c = a3 - 3 * mu * a2 + 2 * mu * mu * mu, m4c = a4 - 4 * mu * a3 + 6 * mu * mu * a2 - 3 * mu * mu * mu * mu;
                double k1 = mu, k2 = m2 * nn / (nn - 1), k3 = m3c * nn * nn / ((nn - 1) * (nn - 2));
                double k4 = nn * nn * ((nn + 1) * m4c - 3 * (nn - 1) * m2 * m2) / ((nn - 1) * (nn - 2) * (nn - 3));
                Eo += ge[g]; wn += nn; w1 += nn * k1; w2 += nn * k2; w3 += nn * k3; w4 += nn * k4;
                if (!havep) continue;
                double lam = mu, P2, P3, P4;
                if (lam <= 0) { E2 += nn; E3 += nn; E4 += nn; continue; }
                double rho = prho[k], b[4]; bincum(lam / (1 - rho), 1 - rho, b);
                double c1 = lam, c2 = rho * lam, c3 = b[2] + pe3[k] * lam, c4 = b[3] + pe4[k] * lam;
                P2 = pow(rho, lam / (1 - rho));
                P3 = m3(c1, c2, c3); if (P3 < 0) P3 = P2;
                double kk[4] = {c1, c2, c3, c4}; P4 = m4(kk); if (P4 < 0) { P4 = P3; f4++; }
                E2 += nn * P2; E3 += nn * P3; E4 += nn * P4; }
            if (havep) printf(" | %d %.0f %.4f %.4f %.4f %ld", k, Eo, E2, E3, E4, f4);
            else printf(" | %d %.0f %.5f %.5f %.5f %.5f", k, Eo, w1 / wn, w2 / wn, w3 / wn, w4 / wn);
        }
        printf("\n"); fflush(stdout);
    }
    return 0;
}
