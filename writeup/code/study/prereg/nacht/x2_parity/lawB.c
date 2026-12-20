#include "f2fit.h"
#include <math.h>
#undef iszero
static P2 Ptab[2][1200]; static int nP[2];
static void run_L(const P2 *L, int *b1_exc, double pool[][2][2], int di, int *cells, int *cells_ok) {
    int d = deg(L);
    Crit c; crit_info(L, &c);
    Solver s; solver_init(&s);
    for (int i = 0; i < nirr; i++) {
        P2 g = gcd(c.R, irr[i]); if (deg(&g) > 0) continue;
        uint64_t v; if (featurize(&irr[i], &c.Mfull, 0, &v) < 0) continue;
        solver_add(&s, v, eps_bit(&irr[i], L, d));
    }
    printf("L="); print_poly(stdout, L); printf(" d=%d a=%d degM=%d train_incons=%d", d, c.a, deg(&c.Mfull), s.inconsistent);
    for (int mi = 0; mi < 2; mi++) {
        int m = 12 + mi;
        long npred = 0, nirrc = 0, unpred = 0, mism = 0, irr_plus = 0;
        for (int i = 0; i < nP[mi]; i++) {
            P2 *P = &Ptab[mi][i];
            P2 g = gcd(c.R, *P); if (deg(&g) > 0) continue;
            uint64_t v; featurize(P, &c.Mfull, 0, &v);
            int y; int ok = solver_predict(&s, v, &y);
            P2 G = compose(P, L);
            int nul = nullity_berlekamp(&G);
            int actual_minus = nul & 1;
            int irrd = (nul == 1);
            if (!ok) { unpred++; continue; }
            int pred_minus = (y == 0);
            if (pred_minus != actual_minus) mism++;
            if (pred_minus) npred++;
            if (irrd) { nirrc++; if (!pred_minus) irr_plus++; }
        }
        *b1_exc += mism + irr_plus + unpred;
        double cl = npred ? (double)d * nirrc / npred : 0;
        double p = 2.0 / d;
        double se = npred ? d * sqrt(npred * p * (1 - p)) / npred : 0;
        int cell = npred >= 100, okc = cell && fabs(cl - 2) <= 3.5 * se + 0.10;
        if (cell) { (*cells)++; *cells_ok += okc; pool[di][mi][0] += npred; pool[di][mi][1] += nirrc; }
        printf(" | m=%d Npred=%ld Nirr=%ld c=%.3f se=%.3f cell=%d ok=%d unpred=%ld mism=%ld irr_pluspred=%ld", m, npred, nirrc, cl, se, cell, okc, unpred, mism, irr_plus);
    }
    printf("\n"); fflush(stdout);
}
int main(void) {
    build_irr(10);
    for (int mi = 0; mi < 2; mi++) {
        int m = 12 + mi; nP[mi] = 0;
        for (uint64_t cc = 0; cc < (1ULL << m); cc++) { P2 f = from_u64(cc | (1ULL << m)); if (is_irred(&f)) Ptab[mi][nP[mi]++] = f; }
    }
    int b1_exc = 0, cells = 0, cells_ok = 0;
    double pool[3][2][2] = {{{0}}};
    int ds[3] = {5, 7, 11};
    P2 excl[4];
    excl[0] = from_u64(1ULL << 5); excl[1] = from_u64(1ULL << 7); excl[2] = from_u64((1ULL << 7) | (1ULL << 5) | 2);
    excl[3] = from_u64((1ULL << 11) | (1ULL << 9) | (1ULL << 5) | (1ULL << 3) | 2);
    P2 x11 = from_u64(1ULL << 11);
    for (int di = 0; di < 2; di++) {
        int d = ds[di];
        for (uint64_t cc = 0; cc < (1ULL << (d - 2)); cc++) {
            P2 L = from_u64((cc << 1) | (1ULL << d));
            int ex = 0; for (int j = 0; j < 4; j++) { P2 x = add(L, &excl[j]); if (iszero(&x)) ex = 1; }
            if (ex) { printf("excluded "); print_poly(stdout, &L); printf("\n"); continue; }
            run_L(&L, &b1_exc, pool, di, &cells, &cells_ok);
        }
    }
    seed(2026121712ULL);
    int n11 = 0;
    while (n11 < 30) {
        P2 L = from_u64(((rnd() & 0x1FF) << 1) | (1ULL << 11));
        P2 x = add(L, &excl[3]); P2 y = add(L, &x11);
        if (iszero(&x) || iszero(&y)) { printf("excluded "); print_poly(stdout, &L); printf("\n"); continue; }
        run_L(&L, &b1_exc, pool, 2, &cells, &cells_ok);
        n11++;
    }
    printf("B1 exceptions (mismatch + irreducible with predicted +1 + unpredictable) = %d\n", b1_exc);
    for (int di = 0; di < 3; di++) for (int mi = 0; mi < 2; mi++) {
        double np = pool[di][mi][0], ni = pool[di][mi][1]; int d = ds[di];
        double p = 2.0 / d, cp = np ? d * ni / np : 0, se = np ? d * sqrt(np * p * (1 - p)) / np : 0;
        printf("B2 d=%d m=%d sumNpred=%.0f sumNirr=%.0f c_pool=%.4f SE=%.4f tol=%.4f %s\n", d, 12 + mi, np, ni, cp, se, 3 * se + 0.05, fabs(cp - 2) <= 3 * se + 0.05 ? "PASS" : "FAIL");
    }
    printf("B3 cells ok %d/%d = %.3f\n", cells_ok, cells, cells ? (double)cells_ok / cells : 0);
    return 0;
}
