#include "f2fit.h"
#define K 12
static P2 rand_poly(int k) { P2 f = zero(); for (int i = 0; i < k; i++) if (rnd() & 1) setbit(&f, i); setbit(&f, k); return f; }
int main(void) {
    seed(2026121711ULL);
    build_irr(8);
    int passA1 = 0, nA2 = 0, passA2 = 0, nL = 0;
    while (nL < 40) {
        int d = 6 + rnd() % 4;
        P2 L = rand_poly(d);
        P2 dL = deriv(&L); if (iszero(&dL)) continue;
        Crit c; crit_info(&L, &c);
        if (c.a > 4) continue;
        nL++;
        long S[K + 1], N[K + 1], T[K + 1];
        S[0] = N[0] = T[0] = 1;
        for (int k = 1; k <= K; k++) {
            S[k] = N[k] = T[k] = 0;
            for (uint64_t cc = 0; cc < (1ULL << k); cc++) {
                P2 F = from_u64(cc | (1ULL << k));
                P2 g = gcd(c.R, F); if (deg(&g) > 0) continue;
                P2 G = compose(&F, &L);
                int lg = lam(&G), lf = lam(&F);
                int e = (d & 1) ? lg * lf : lg;
                S[k] += e; N[k]++; T[k] += lg;
            }
        }
        int tb = 0;
        for (int sgn = -1; sgn <= 1; sgn += 2) {
            int ok = 1; long p = 1;
            for (int k = 1; k <= K; k++) { p *= sgn; if (S[k] != p * N[k]) ok = 0; }
            if (ok) tb = sgn;
        }
        int b1zero = (d & 1) || (4 * c.a + 2 > d);
        int k0 = 2 * c.a + 1 - (b1zero ? 1 : 0);
        int vanish = 1;
        for (int k = k0; k <= K; k++) if (k >= 1 && S[k] != 0) vanish = 0;
        int first = K + 1;
        for (int k = K; k >= 1; k--) { if (S[k] == 0) first = k; else break; }
        int a1 = (tb != 0) || vanish;
        passA1 += a1;
        printf("L="); print_poly(stdout, &L);
        printf(" d=%d a=%d degR=%d TB=%d k0=%d vanish_from=%d A1=%s S:", d, c.a, deg(&c.R), tb, k0, first, a1 ? "ok" : "FAIL");
        for (int k = 1; k <= K; k++) printf(" %ld", S[k]);
        if ((d & 1) && tb == 0) {
            long Zr[K + 1] = {0}, Z2[K + 1] = {0}, E[K + 1] = {0}, Ei[K + 1] = {0}, G[K + 1] = {0};
            Zr[0] = 1;
            for (int g = 0; g < c.nm; g++) {
                int dp = deg(&c.mu[g]);
                for (int k = K; k >= dp; k--) Zr[k] -= Zr[k - dp];
            }
            for (int k = 1; k <= K; k++) Zr[k] += 2 * Zr[k - 1];
            for (int k = 0; 2 * k <= K; k++) Z2[2 * k] = Zr[k];
            for (int j = 0; j <= 2 * c.a && j <= K; j++) E[j] = S[j];
            Ei[0] = 1;
            for (int k = 1; k <= K; k++) { long s = 0; for (int j = 1; j <= k; j++) s += E[j] * Ei[k - j]; Ei[k] = -s; }
            for (int k = 0; k <= K; k++) { long s = 0; for (int j = 0; j <= k; j++) s += Z2[j] * Ei[k - j]; G[k] = s; }
            int ok = 1;
            for (int k = 1; k <= K; k++) if (G[k] != T[k]) ok = 0;
            nA2++; passA2 += ok;
            printf(" | A2=%s T:", ok ? "ok" : "FAIL");
            for (int k = 1; k <= K; k++) printf(" %ld", T[k]);
            printf(" pred:");
            for (int k = 1; k <= K; k++) printf(" %ld", G[k]);
        }
        printf("\n");
        fflush(stdout);
    }
    printf("A1: %d/%d L pass\nA2: %d/%d odd-d non-TB L pass\n", passA1, nL, passA2, nA2);
    return 0;
}
