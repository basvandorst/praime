#include "f2lib.h"

static P2 irr[400];
static int nirr;

static void build_irr(int maxd) {
    nirr = 0;
    for (int n = 1; n <= maxd; n++)
        for (uint64_t c = 0; c < (1ULL << n); c++) {
            P2 f = from_u64(c | (1ULL << n));
            if (is_irred(&f)) irr[nirr++] = f;
        }
}

static P2 minpoly_of(const P2 *g, const P2 *rho) {
    int n = deg(rho);
    P2 pw[16], comb[16];
    pw[0] = mono(0);
    for (int i = 1; i <= n; i++) pw[i] = mulmod(&pw[i - 1], g, rho);
    P2 basis[16], bcomb[16];
    int piv[16], nb = 0;
    for (int i = 0; i <= n; i++) {
        P2 v = pw[i], c = mono(i);
        for (int j = 0; j < nb; j++)
            if (bit(&v, piv[j])) { v = add(v, &basis[j]); c = add(c, &bcomb[j]); }
        if (iszero(&v)) return c;
        basis[nb] = v; bcomb[nb] = c; piv[nb] = deg(&v); nb++;
    }
    (void)comb;
    return zero();
}

static int eps_const_degree(const P2 *L, const P2 *A, int d, int k, int *val) {
    int first = 0;
    for (uint64_t c = 0; c < (1ULL << k); c++) {
        P2 F = from_u64(c | (1ULL << k));
        P2 G = compose(&F, L);
        P2 g = gcd(*A, G);
        if (deg(&g) > 0) continue;
        int e = lam(&G);
        if (d & 1) e *= lam(&F);
        if (!first) { first = e; continue; }
        if (e != first) return 0;
    }
    *val = first;
    return 1;
}

int main(int argc, char **argv) {
    int dmin = atoi(argv[1]), dmax = atoi(argv[2]);
    int verbose = argc > 3 ? atoi(argv[3]) : 0;
    int aonly = argc > 4 ? atoi(argv[4]) : -1;
    build_irr(8);
    for (int d = dmin; d <= dmax; d++) {
        long tot = 0, tb = 0, suff = 0, suff_tb = 0, nec = 0, nec_tb = 0, res = 0, res_tb = 0, badk2 = 0, tame_all = 0, tame_all_tb = 0;
        for (uint64_t c = 0; c < (1ULL << (d - 1)); c++) {
            P2 L = from_u64((c << 1) | (1ULL << d));
            P2 dL = deriv(&L);
            if (iszero(&dL)) continue;
            P2 A = sqrtp(&dL);
            int a = deg(&A);
            if (aonly >= 0 && a != aonly) continue;
            tot++;
            P2 rhos[16]; int mult[16], e_of[16], tame[16], nr = 0;
            P2 rem = A;
            for (int i = 0; i < nirr && deg(&rem) > 0; i++) {
                int m = 0; P2 r;
                for (;;) { P2 qq = pdiv(rem, &irr[i], &r); if (!iszero(&r)) break; rem = qq; m++; }
                if (m) { rhos[nr] = irr[i]; mult[nr] = m; nr++; }
            }
            for (int i = 0; i < nr; i++) {
                int e = 0;
                for (int j = 1; j <= d; j++) {
                    P2 h = hasse(&L, j); P2 r = pmod(h, &rhos[i]);
                    if (!iszero(&r)) { e = j; break; }
                }
                e_of[i] = e;
                tame[i] = (e & 1);
            }
            P2 mus[16]; int nm = 0, grp[16];
            for (int i = 0; i < nr; i++) {
                P2 Lr = pmod(L, &rhos[i]);
                P2 mu = minpoly_of(&Lr, &rhos[i]);
                int g = -1;
                for (int j = 0; j < nm; j++) { P2 x = add(mu, &mus[j]); if (iszero(&x)) g = j; }
                if (g < 0) { mus[nm] = mu; g = nm++; }
                grp[i] = g;
            }
            int all_tame = 1;
            for (int i = 0; i < nr; i++) if (!tame[i]) all_tame = 0;
            int inf_ok = (d & 1) || (4 * a + 2 > d);
            int is_suff = all_tame && inf_ok;
            int is_nec = 0;
            for (int g = 0; g < nm; g++) {
                int dp = deg(&mus[g]), wild_pts = 0, e2 = 0;
                for (int i = 0; i < nr; i++) if (grp[i] == g && !tame[i]) { wild_pts += deg(&rhos[i]) / dp; if (e_of[i] == 2) e2 = 1; }
                if (wild_pts == 1 && e2) is_nec = 1;
            }
            int v1 = 0, v2 = 0;
            int t = eps_const_degree(&L, &A, d, 2 * a + 1, &v1);
            if (t) { t = eps_const_degree(&L, &A, d, 2 * a + 2, &v2); if (t && v2 != 1) badk2++; }
            tb += t;
            if (all_tame) { tame_all++; tame_all_tb += t; }
            if (is_suff) { suff++; suff_tb += t; }
            else if (is_nec) { nec++; nec_tb += t; }
            else { res++; res_tb += t; }
            if (verbose && t) {
                printf("  TB d=%d L=", d); print_poly(stdout, &L);
                printf(" a=%d chi_b0=%d class=%s rhos:", a, v1, is_suff ? "suff" : (is_nec ? "nec" : "res"));
                for (int i = 0; i < nr; i++) { printf(" ["); print_poly(stdout, &rhos[i]); printf("^%d e=%d g=%d]", mult[i], e_of[i], grp[i]); }
                printf("\n");
            }
        }
        printf("d=%d total=%ld TB=%ld suff=%ld suff_TB=%ld nec=%ld nec_TB=%ld residual=%ld residual_TB=%ld alltame=%ld alltame_TB=%ld k2_violations=%ld\n",
               d, tot, tb, suff, suff_tb, nec, nec_tb, res, res_tb, tame_all, tame_all_tb, badk2);
        fflush(stdout);
    }
    return 0;
}
