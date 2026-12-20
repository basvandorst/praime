#include "f2fit.h"

static P2 rand_poly(int k) { P2 f = zero(); for (int i = 0; i < k; i++) if (rnd() & 1) setbit(&f, i); setbit(&f, k); return f; }
static P2 rand_irred(int k) { for (;;) { P2 f = rand_poly(k); if (is_irred(&f)) return f; } }

typedef struct { int train_incons, ntest, npred, mism; } Res;

static Res run(const P2 *L, const P2 *R, const P2 *M, int use_s, int dtrain, P2 *tests, int ntests) {
    Res r = {0, 0, 0, 0};
    int d = deg(L);
    Solver s; solver_init(&s);
    for (int i = 0; i < nirr; i++) {
        if (deg(&irr[i]) > dtrain) break;
        P2 g = gcd(*R, irr[i]); if (deg(&g) > 0) continue;
        uint64_t v; if (featurize(&irr[i], M, use_s, &v) < 0) continue;
        solver_add(&s, v, eps_bit(&irr[i], L, d));
    }
    r.train_incons = s.inconsistent;
    for (int i = 0; i < ntests; i++) {
        uint64_t v; if (featurize(&tests[i], M, use_s, &v) < 0) continue;
        r.ntest++;
        int y; if (!solver_predict(&s, v, &y)) continue;
        r.npred++;
        if (y != eps_bit(&tests[i], L, d)) r.mism++;
    }
    return r;
}

int main(int argc, char **argv) {
    uint64_t sd = strtoull(argv[1], 0, 10);
    int nL = atoi(argv[2]), dlo = atoi(argv[3]), dhi = atoi(argv[4]);
    seed(sd);
    build_irr(10);
    long tot[4][4] = {{0}};
    int coprime_bad = 0, Rdeg_bad = 0; long ctrl[4] = {0};
    for (int it = 0; it < nL; it++) {
        int d = dlo + rnd() % (dhi - dlo + 1);
        P2 L = rand_poly(d);
        P2 dL = deriv(&L); if (iszero(&dL)) { it--; continue; }
        Crit c; crit_info(&L, &c);
        if (deg(&c.Mfull) > 45) { it--; continue; }
        if (deg(&c.R) != c.a) Rdeg_bad++;
        P2 tests[60]; int nt = 0;
        while (nt < 60) {
            P2 F = (nt < 40) ? rand_irred(11 + rnd() % 3) : rand_poly(11 + rnd() % 3);
            P2 g = gcd(c.R, F);
            P2 G = compose(&F, &L); P2 h = gcd(c.A, G);
            if ((deg(&g) > 0) != (deg(&h) > 0)) coprime_bad++;
            if (deg(&g) > 0) continue;
            tests[nt++] = F;
        }
        int odd_or_big = (d & 1) || (4 * c.a + 2 > d);
        Res r0 = run(&L, &c.R, &c.Mfull, 1, 10, tests, nt);
        Res r1 = odd_or_big ? run(&L, &c.R, &c.Mfull, 0, 10, tests, nt) : (Res){-1, 0, 0, 0};
        if (!odd_or_big) { Res rc = run(&L, &c.R, &c.Mfull, 0, 10, tests, nt); ctrl[0]++; ctrl[1] += rc.train_incons > 0 || rc.mism > 0; }
        if (c.nm > 0) {
            int gw = -1;
            for (int g = 0; g < c.nm; g++) if (c.wildpi[g]) gw = g;
            if (gw >= 0) {
                P2 Mc = mono(0);
                for (int g = 0; g < c.nm; g++) if (c.wildpi[g] && g != gw) { P2 u = ppow(&c.mu[g], 2 * c.vpi[g] - 1); Mc = mul(&Mc, &u); }
                P2 u = ppow(&c.mu[gw], 2 * c.vpi[gw] - 2); Mc = mul(&Mc, &u);
                Res rc = run(&L, &c.R, &Mc, 1, 10, tests, nt); ctrl[2]++; ctrl[3] += rc.train_incons > 0 || rc.mism > 0;
            }
        }
        Res r2 = run(&L, &c.R, &c.Mwild, 1, 10, tests, nt);
        Res r3 = odd_or_big ? run(&L, &c.R, &c.Mwild, 0, 10, tests, nt) : (Res){-1, 0, 0, 0};
        Res rr[4] = {r0, r1, r2, r3};
        printf("L="); print_poly(stdout, &L);
        printf(" d=%d a=%d degMfull=%d degMwild=%d nowild=%d", d, c.a, deg(&c.Mfull), deg(&c.Mwild), deg(&c.Mwild) == 0);
        for (int j = 0; j < 4; j++) {
            printf(" | m%d incons=%d pred=%d/%d mism=%d", j, rr[j].train_incons, rr[j].npred, rr[j].ntest, rr[j].mism);
            if (rr[j].train_incons >= 0) { tot[j][0]++; tot[j][1] += rr[j].train_incons; tot[j][2] += rr[j].npred; tot[j][3] += rr[j].mism; }
        }
        printf("\n");
        fflush(stdout);
    }
    const char *names[4] = {"Mfull+s", "Mfull-no-s(odd d or 4a+2>d)", "Mwild+s", "Mwild-no-s(odd d or 4a+2>d)"};
    for (int j = 0; j < 4; j++)
        printf("TOTAL %s: L=%ld train_inconsistencies=%ld predicted=%ld mismatches=%ld\n", names[j], tot[j][0], tot[j][1], tot[j][2], tot[j][3]);
    printf("CONTROL drop s for even d with 4a+2<=d: L=%ld failing=%ld\nCONTROL lower one wild exponent by 1: L=%ld failing=%ld\n", ctrl[0], ctrl[1], ctrl[2], ctrl[3]);
    printf("coprimality_check_disagreements=%d Rdeg_bad=%d\n", coprime_bad, Rdeg_bad);
    return 0;
}
