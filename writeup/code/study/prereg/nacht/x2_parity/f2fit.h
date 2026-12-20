#include "f2lib.h"

static P2 invmod(P2 a, const P2 *m, int *ok) {
    P2 r0 = *m, r1 = pmod(a, m), s0 = zero(), s1 = mono(0);
    while (!iszero(&r1)) {
        P2 r; P2 q = pdiv(r0, &r1, &r);
        r0 = r1; r1 = r;
        P2 t = mul(&q, &s1); P2 ns = add(s0, &t);
        s0 = s1; s1 = ns;
    }
    *ok = isone(&r0);
    return pmod(s0, m);
}

#define MAXF 64
typedef struct { uint64_t v; int y; } Row;

static int featurize(const P2 *F, const P2 *M, int use_s, uint64_t *out) {
    int k = deg(F), dm = deg(M), n = 0;
    uint64_t v = 0;
    if (k & 1) v |= 1ULL << n;
    n++;
    if (use_s) { if (k >= 1 && bit(F, k - 1)) v |= 1ULL << n; n++; }
    if (dm > 0) {
        int ok; P2 iv = invmod(*F, M, &ok);
        if (!ok) return -1;
        P2 dF = deriv(F); P2 g = mulmod(&dF, &iv, M);
        for (int i = 0; i < dm; i++) { if (bit(&g, i)) v |= 1ULL << n; n++; }
    }
    *out = v;
    return n;
}

typedef struct { uint64_t piv_row[MAXF]; int piv_y[MAXF]; int has[MAXF]; int inconsistent; } Solver;

static void solver_init(Solver *s) { memset(s, 0, sizeof *s); }

static void solver_add(Solver *s, uint64_t v, int y) {
    for (int b = 63; b >= 0; b--) {
        if (!((v >> b) & 1)) continue;
        if (!s->has[b]) { s->has[b] = 1; s->piv_row[b] = v; s->piv_y[b] = y; return; }
        v ^= s->piv_row[b]; y ^= s->piv_y[b];
    }
    if (y) s->inconsistent++;
}

static int solver_predict(const Solver *s, uint64_t v, int *y) {
    int acc = 0;
    for (int b = 63; b >= 0; b--) {
        if (!((v >> b) & 1)) continue;
        if (!s->has[b]) return 0;
        v ^= s->piv_row[b]; acc ^= s->piv_y[b];
    }
    *y = acc;
    return 1;
}

static int eps_bit(const P2 *F, const P2 *L, int d) {
    P2 G = compose(F, L);
    int e = lam(&G);
    if (d & 1) e *= lam(F);
    return e < 0;
}

static P2 radical_sqfree_part(const P2 *R) {
    P2 dR = deriv(R);
    if (iszero(&dR)) { P2 s = sqrtp(R); return radical_sqfree_part(&s); }
    P2 g = gcd(*R, dR);
    P2 u = pdiv(*R, &g, NULL);
    if (deg(&g) == 0) return *R;
    P2 rg = radical_sqfree_part(&g);
    P2 l = gcd(u, rg);
    P2 t = mul(&u, &rg);
    return pdiv(t, &l, NULL);
}

static P2 irr[600];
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
    P2 pw[20], basis[20], bcomb[20];
    int piv[20], nb = 0;
    pw[0] = mono(0);
    for (int i = 1; i <= n; i++) pw[i] = mulmod(&pw[i - 1], g, rho);
    for (int i = 0; i <= n; i++) {
        P2 v = pw[i], c = mono(i);
        for (int j = 0; j < nb; j++)
            if (bit(&v, piv[j])) { v = add(v, &basis[j]); c = add(c, &bcomb[j]); }
        if (iszero(&v)) return c;
        basis[nb] = v; bcomb[nb] = c; piv[nb] = deg(&v); nb++;
    }
    return zero();
}

static P2 ppow(const P2 *a, int e) { P2 r = mono(0); for (int i = 0; i < e; i++) r = mul(&r, a); return r; }

typedef struct {
    P2 A, R, Mfull, Mwild;
    int a, nr, nm;
    P2 rho[20], mu[20];
    int mult[20], e[20], tame[20], grp[20], vpi[20], wildpi[20];
} Crit;

static void crit_info(const P2 *L, Crit *c) {
    int d = deg(L);
    P2 dL = deriv(L);
    c->A = sqrtp(&dL);
    c->a = deg(&c->A);
    c->nr = 0; c->nm = 0;
    P2 rem = c->A;
    for (int i = 0; i < nirr && deg(&rem) > 0; i++) {
        int m = 0; P2 r;
        for (;;) { P2 qq = pdiv(rem, &irr[i], &r); if (!iszero(&r)) break; rem = qq; m++; }
        if (m) { c->rho[c->nr] = irr[i]; c->mult[c->nr] = m; c->nr++; }
    }
    for (int i = 0; i < c->nr; i++) {
        int e = 0;
        for (int j = 1; j <= d; j++) { P2 h = hasse(L, j); P2 r = pmod(h, &c->rho[i]); if (!iszero(&r)) { e = j; break; } }
        c->e[i] = e; c->tame[i] = e & 1;
        P2 Lr = pmod(*L, &c->rho[i]);
        P2 mu = minpoly_of(&Lr, &c->rho[i]);
        int g = -1;
        for (int j = 0; j < c->nm; j++) { P2 x = add(mu, &c->mu[j]); if (iszero(&x)) g = j; }
        if (g < 0) { c->mu[c->nm] = mu; c->vpi[c->nm] = 0; c->wildpi[c->nm] = 0; g = c->nm++; }
        c->grp[i] = g;
        c->vpi[g] += c->mult[i] * deg(&c->rho[i]) / deg(&mu);
        if (!c->tame[i]) c->wildpi[g] = 1;
    }
    c->R = mono(0); c->Mfull = mono(0); c->Mwild = mono(0);
    for (int g = 0; g < c->nm; g++) {
        P2 t = ppow(&c->mu[g], c->vpi[g]); c->R = mul(&c->R, &t);
        P2 u = ppow(&c->mu[g], 2 * c->vpi[g] - 1); c->Mfull = mul(&c->Mfull, &u);
        if (c->wildpi[g]) c->Mwild = mul(&c->Mwild, &u);
    }
}
