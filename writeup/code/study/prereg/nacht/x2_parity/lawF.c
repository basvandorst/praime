#include "f2fit.h"
#define K 12
static P2 rand_poly(int k) { P2 f = zero(); for (int i = 0; i < k; i++) if (rnd() & 1) setbit(&f, i); setbit(&f, k); return f; }
static P2 rand_irred(int k) { for (;;) { P2 f = rand_poly(k); if (is_irred(&f)) return f; } }

static int works(const P2 *L, const P2 *R, const P2 *M, int use_s, P2 *tests, int nt) {
    int d = deg(L);
    Solver s; solver_init(&s);
    for (int i = 0; i < nirr; i++) {
        P2 g = gcd(*R, irr[i]); if (deg(&g) > 0) continue;
        uint64_t v; if (featurize(&irr[i], M, use_s, &v) < 0) continue;
        solver_add(&s, v, eps_bit(&irr[i], L, d));
    }
    if (s.inconsistent) return 0;
    for (int i = 0; i < nt; i++) {
        uint64_t v; if (featurize(&tests[i], M, use_s, &v) < 0) return 0;
        int y; if (!solver_predict(&s, v, &y)) return 0;
        if (y != eps_bit(&tests[i], L, d)) return 0;
    }
    return 1;
}

int main(void) {
    seed(2026121731ULL);
    build_irr(10);
    int nL = 0, f1_bad = 0, f2_pass = 0, f3_bad = 0, njpi = 0;
    while (nL < 60) {
        int d = 6 + rnd() % 5;
        P2 L = rand_poly(d);
        P2 dL = deriv(&L); if (iszero(&dL)) continue;
        Crit c; crit_info(&L, &c);
        if (c.a > 4) continue;
        nL++;
        P2 tests[60]; int nt = 0;
        while (nt < 60) {
            P2 F = (nt < 40) ? rand_irred(11 + rnd() % 3) : rand_poly(11 + rnd() % 3);
            P2 g = gcd(c.R, F); if (deg(&g) > 0) continue;
            tests[nt++] = F;
        }
        int j[20];
        for (int g = 0; g < c.nm; g++) {
            j[g] = -1;
            for (int jj = 0; jj <= 2 * c.vpi[g] - 1; jj++) {
                P2 M = mono(0);
                for (int h = 0; h < c.nm; h++) { P2 u = ppow(&c.mu[h], h == g ? jj : 2 * c.vpi[h] - 1); M = mul(&M, &u); }
                if (works(&L, &c.R, &M, 1, tests, nt)) { j[g] = jj; break; }
            }
            njpi++;
            if (j[g] >= 2 && j[g] % 2 == 0) f1_bad++;
            if (j[g] < 0) f1_bad++;
        }
        P2 Mmin = mono(0);
        for (int g = 0; g < c.nm; g++) { P2 u = ppow(&c.mu[g], j[g] < 0 ? 0 : j[g]); Mmin = mul(&Mmin, &u); }
        int comb_ok = works(&L, &c.R, &Mmin, 1, tests, nt);
        int b1 = !works(&L, &c.R, &Mmin, 0, tests, nt);
        int f3 = 0;
        for (int g = 0; g < c.nm; g++) {
            int dp = deg(&c.mu[g]), wild_pts = 0, e2 = 0, alltame = 1;
            for (int i = 0; i < c.nr; i++) if (c.grp[i] == g) { if (!c.tame[i]) { alltame = 0; wild_pts += deg(&c.rho[i]) / dp; if (c.e[i] == 2) e2 = 1; } }
            if (alltame && j[g] != 0) f3++;
            if (wild_pts == 1 && e2 && j[g] < 1) f3++;
        }
        f3_bad += f3;
        int degf = 0, extra = 0, anyj = 0;
        for (int g = 0; g < c.nm; g++) { int dp = deg(&c.mu[g]); if (j[g] > 0) { degf += (j[g] + 1) * dp; anyj = 1; } else extra += dp; }
        int kstar = degf + b1 + extra;
        long S[K + 1], N[K + 1];
        for (int k = 1; k <= K; k++) {
            S[k] = N[k] = 0;
            for (uint64_t cc = 0; cc < (1ULL << k); cc++) {
                P2 F = from_u64(cc | (1ULL << k));
                P2 g = gcd(c.R, F); if (deg(&g) > 0) continue;
                P2 G = compose(&F, &L);
                int e = lam(&G); if (d & 1) e *= lam(&F);
                S[k] += e; N[k]++;
            }
        }
        int ok;
        if (!anyj && !b1) {
            ok = 0;
            for (int sg = -1; sg <= 1; sg += 2) { int t = 1; long p = 1; for (int k = 1; k <= K; k++) { p *= sg; if (S[k] != p * N[k]) t = 0; } if (t) ok = 1; }
        } else {
            ok = 1;
            for (int k = kstar; k <= K; k++) if (k >= 1 && S[k] != 0) ok = 0;
            if (kstar - 1 >= 1 && kstar - 1 <= K && S[kstar - 1] == 0) ok = 0;
        }
        f2_pass += ok;
        printf("L="); print_poly(stdout, &L);
        printf(" d=%d a=%d pis:", d, c.a);
        for (int g = 0; g < c.nm; g++) { printf(" ["); print_poly(stdout, &c.mu[g]); printf(" v=%d j=%d wild=%d]", c.vpi[g], j[g], c.wildpi[g]); }
        printf(" comb_ok=%d b1=%d kstar=%d F2=%s S:", comb_ok, b1, kstar, ok ? "ok" : "FAIL");
        for (int k = 1; k <= K; k++) printf(" %ld", S[k]);
        printf("\n"); fflush(stdout);
    }
    printf("F1: bad (even j>=2 or undetermined) = %d of %d (L, pi) pairs\nF2: %d/%d L pass\nF3: exceptions = %d\n", f1_bad, njpi, f2_pass, nL, f3_bad);
    return 0;
}
