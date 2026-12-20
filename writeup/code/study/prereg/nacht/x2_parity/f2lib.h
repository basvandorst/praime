#include <stdint.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#define W 10
typedef struct { uint64_t w[W]; } P2;

static int deg(const P2 *a) {
    for (int i = W - 1; i >= 0; i--)
        if (a->w[i]) return 64 * i + 63 - __builtin_clzll(a->w[i]);
    return -1;
}
static int bit(const P2 *a, int i) { return (a->w[i >> 6] >> (i & 63)) & 1; }
static void setbit(P2 *a, int i) { a->w[i >> 6] |= 1ULL << (i & 63); }
static void flipbit(P2 *a, int i) { a->w[i >> 6] ^= 1ULL << (i & 63); }
static P2 zero(void) { P2 r; memset(&r, 0, sizeof r); return r; }
static P2 mono(int i) { P2 r = zero(); setbit(&r, i); return r; }
static P2 from_u64(uint64_t x) { P2 r = zero(); r.w[0] = x; return r; }
static int iszero(const P2 *a) { for (int i = 0; i < W; i++) if (a->w[i]) return 0; return 1; }
static int isone(const P2 *a) { if (a->w[0] != 1) return 0; for (int i = 1; i < W; i++) if (a->w[i]) return 0; return 1; }
static P2 add(P2 a, const P2 *b) { for (int i = 0; i < W; i++) a.w[i] ^= b->w[i]; return a; }

static P2 shl(const P2 *a, int s) {
    P2 r = zero();
    int ws = s >> 6, bs = s & 63;
    for (int i = W - 1; i >= ws; i--) {
        uint64_t v = a->w[i - ws] << bs;
        if (bs && i - ws - 1 >= 0) v |= a->w[i - ws - 1] >> (64 - bs);
        r.w[i] = v;
    }
    return r;
}

static P2 mul(const P2 *a, const P2 *b) {
    P2 r = zero();
    int db = deg(b);
    for (int i = 0; i <= db; i++)
        if (bit(b, i)) { P2 t = shl(a, i); r = add(r, &t); }
    return r;
}

static P2 pmod(P2 a, const P2 *m) {
    int dm = deg(m), da;
    while ((da = deg(&a)) >= dm) { P2 t = shl(m, da - dm); a = add(a, &t); }
    return a;
}

static P2 pdiv(P2 a, const P2 *m, P2 *rem) {
    P2 q = zero();
    int dm = deg(m), da;
    while ((da = deg(&a)) >= dm) { P2 t = shl(m, da - dm); a = add(a, &t); setbit(&q, da - dm); }
    if (rem) *rem = a;
    return q;
}

static P2 mulmod(const P2 *a, const P2 *b, const P2 *m) { P2 t = mul(a, b); return pmod(t, m); }

static P2 gcd(P2 a, P2 b) {
    while (!iszero(&b)) { P2 r = pmod(a, &b); a = b; b = r; }
    return a;
}

static P2 deriv(const P2 *a) {
    P2 r = zero();
    int da = deg(a);
    for (int i = 1; i <= da; i += 2) if (bit(a, i)) setbit(&r, i - 1);
    return r;
}

static P2 hasse(const P2 *a, int j) {
    P2 r = zero();
    int da = deg(a);
    for (int i = j; i <= da; i++) if (bit(a, i) && ((i & j) == j)) setbit(&r, i - j);
    return r;
}

static P2 sqrtp(const P2 *a) {
    P2 r = zero();
    int da = deg(a);
    for (int i = 0; i <= da; i += 2) if (bit(a, i)) setbit(&r, i / 2);
    return r;
}

static P2 compose(const P2 *F, const P2 *L) {
    P2 r = zero();
    for (int i = deg(F); i >= 0; i--) {
        r = mul(&r, L);
        if (bit(F, i)) flipbit(&r, 0);
    }
    return r;
}

static int nullity_berlekamp(const P2 *f) {
    int n = deg(f);
    if (n <= 0) return 0;
    static uint64_t M[520][W];
    P2 x2 = mono(2), cur = mono(0);
    P2 x2m = pmod(x2, f);
    for (int i = 0; i < n; i++) {
        for (int k = 0; k < W; k++) M[i][k] = cur.w[k];
        M[i][i >> 6] ^= 1ULL << (i & 63);
        cur = mulmod(&cur, &x2m, f);
    }
    int rank = 0;
    for (int col = 0; col < n && rank < n; col++) {
        int piv = -1;
        for (int r = rank; r < n; r++) if ((M[r][col >> 6] >> (col & 63)) & 1) { piv = r; break; }
        if (piv < 0) continue;
        if (piv != rank) for (int k = 0; k < W; k++) { uint64_t t = M[piv][k]; M[piv][k] = M[rank][k]; M[rank][k] = t; }
        for (int r = 0; r < n; r++)
            if (r != rank && ((M[r][col >> 6] >> (col & 63)) & 1))
                for (int k = 0; k < W; k++) M[r][k] ^= M[rank][k];
        rank++;
    }
    return n - rank;
}

static int omega_par(P2 f) {
    if (deg(&f) <= 0) return 0;
    P2 df = deriv(&f);
    if (iszero(&df)) return 0;
    P2 g = gcd(f, df);
    if (deg(&g) == 0) return nullity_berlekamp(&f) & 1;
    P2 u = pdiv(f, &g, NULL);
    return (nullity_berlekamp(&u) + omega_par(g)) & 1;
}

static int lam(const P2 *f) { return omega_par(*f) ? -1 : 1; }

static int is_sqfree(const P2 *f) {
    P2 df = deriv(f);
    if (iszero(&df)) return deg(f) <= 0;
    P2 g = gcd(*f, df);
    return deg(&g) == 0;
}

static int is_irred(const P2 *f) {
    if (deg(f) <= 0) return 0;
    if (!is_sqfree(f)) return 0;
    return nullity_berlekamp(f) == 1;
}

static uint64_t rng_state = 88172645463325252ULL;
static uint64_t rnd(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return rng_state;
}
static void seed(uint64_t s) { rng_state = s * 0x9E3779B97F4A7C15ULL + 1; for (int i = 0; i < 20; i++) rnd(); }

static void print_poly(FILE *o, const P2 *a) {
    int d = deg(a);
    if (d < 0) { fprintf(o, "0"); return; }
    for (int i = d; i >= 0; i--) fputc(bit(a, i) ? '1' : '0', o);
}
