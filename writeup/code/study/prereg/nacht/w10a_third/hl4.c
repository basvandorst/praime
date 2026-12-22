/* hl4.c (22 Dec 2026): the pooled class-count distribution of bins.c, for the true primes (D0 = 0) or for the
   Hardy-Littlewood sieve model of hlmodel.c at level D0 (polynomials of degree >= D with no irreducible factor of
   degree <= D0 are kept at random with probability I(k)/#survivors; degrees < D are the true primes).  The model is
   HL truncated at degree D0 with the exact tuple combinatorics of every class, so its excess cumulants are the
   HL_D0 prediction for eps_r.  Same output lines as bins.c:  k bin n S1 S2 S3 S4 E h0 ... h15
   Usage: hl4 D J D0 seed [step] [W=0.05]        (D0 = 0: true primes; for a pure model keep 2*D0 < D)  */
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
static u64 rng = 88172645463325252ULL;
static u64 xs(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static void hlmodel(int D, int D0) {
    u64 size = 1ULL << (NMAX + 1); uint8_t *rough = calloc(size / 8, 1);
    for (int d = 1; d <= D0; d++) for (u64 p = 1ULL << d; p < 2ULL << d; p++) {
        if (is_comp(p)) continue;
        for (int e = 1; e <= NMAX - d; e++) { u64 prod = p << e; rough[prod >> 3] |= 1 << (prod & 7);
            for (u64 i = 1; i < (1ULL << e); i++) { prod ^= p << __builtin_ctzll(i); rough[prod >> 3] |= 1 << (prod & 7); } } }
    u32 *nl = malloc(sizeof(u32) * (nprimes + 4000000)); long cnt = 0, nds[40];
    for (int n = 1; n <= NMAX; n++) {
        nds[n] = cnt; long Ik = dstart[n + 1] - dstart[n];
        if (n < D) { for (long i = dstart[n]; i < dstart[n + 1]; i++) nl[cnt++] = plist[i]; continue; }
        long S = 0;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!((rough[x >> 3] >> (x & 7)) & 1)) S++;
        double p = (double)Ik / S;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++)
            if (!((rough[x >> 3] >> (x & 7)) & 1) && (xs() >> 11) * (1.0 / 9007199254740992.0) < p) nl[cnt++] = (u32)x;
        fprintf(stderr, "deg %d: I %ld survivors %ld kept %ld\n", n, Ik, S, cnt - nds[n]);
    }
    nds[NMAX + 1] = cnt; plist = nl; for (int n = 1; n <= NMAX + 1; n++) dstart[n] = nds[n]; free(rough);
}
#define NB 400
#define HM 16
int main(int argc, char **argv) {
    int D = atoi(argv[1]), J = atoi(argv[2]), D0 = atoi(argv[3]); rng += atoi(argv[4]);
    int step = argc > 5 ? atoi(argv[5]) : 1; double W = argc > 6 ? atof(argv[6]) : 0.05;
    NMAX = D + J; sieve();
    u64 Q = 1; { u64 fac[] = {2, 3, 7, 11, 13}; for (int i = 0; i < 5; i++) { u64 r = 0, a = Q, b = fac[i];
        while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; } Q = r; } }
    u64 NR = 1ULL << D; int G = 1 << deg(Q);
    int *grp = malloc(sizeof(int) * NR); uint8_t *early = calloc(NR, 1);
    for (u64 a = 1; a < NR; a++) { grp[a] = (int)pmod(a, Q); early[a] = is_irr(a); }
    if (D0 > 0) hlmodel(D, D0);          /* after early[] and the modulus test, which use the true primes */
    u32 *cum = malloc(sizeof(u32) * NR);
    double *g1 = calloc(G, 8); long *gn = calloc(G, 8);
    int hb = NMAX + 1 - D; u32 *T = malloc(sizeof(u32) << hb); long idx = 0;
    static double tab[40][NB][5]; static long tabE[40][NB], hist[40][NB][HM + 1];
    for (u64 m = NR; m < 2 * NR; m++) {
        if (!is_irr(m)) continue; if (idx++ % step) continue;
        u64 base[40]; for (int b = 0; b < hb; b++) base[b] = pmod(1ULL << (D + b), m);
        T[0] = 0; for (u64 h = 1; h < (1ULL << hb); h++) T[h] = T[h & (h - 1)] ^ (u32)base[__builtin_ctzll(h)];
        memset(cum, 0, sizeof(u32) * NR);
        for (int k = D; k <= NMAX; k++) {
            for (long i = dstart[k]; i < dstart[k + 1]; i++) { u64 P = plist[i]; cum[(u32)(P & (NR - 1)) ^ T[P >> D]]++; }
            for (int g = 0; g < G; g++) { g1[g] = 0; gn[g] = 0; }
            for (u64 a = 1; a < NR; a++) { if (early[a]) continue; int g = grp[a]; g1[g] += cum[a]; gn[g]++; }
            for (u64 a = 1; a < NR; a++) { if (early[a]) continue; int g = grp[a]; if (gn[g] < 4) continue;
                int b = (int)(g1[g] / gn[g] / W); if (b >= NB) b = NB - 1;
                double y = cum[a]; double *t = tab[k][b];
                t[0] += 1; t[1] += y; t[2] += y * y; t[3] += y * y * y; t[4] += y * y * y * y;
                if (!cum[a]) tabE[k][b]++; hist[k][b][cum[a] > HM ? HM : cum[a]]++; }
        }
    }
    for (int k = D; k <= NMAX; k++) for (int b = 0; b < NB; b++) { if (tab[k][b][0] == 0) continue;
        printf("%d %d %.0f %.0f %.0f %.0f %.0f %ld", k, b, tab[k][b][0], tab[k][b][1], tab[k][b][2], tab[k][b][3], tab[k][b][4], tabE[k][b]);
        for (int h = 0; h <= HM; h++) printf(" %ld", hist[k][b][h]); printf("\n"); }
    return 0;
}
