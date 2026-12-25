/* C twin of hull.py / gcount.py / parity.py: parity of pi(x) and of Q(y) = M(y) mod 2
 * by mu-free towers over convex-hull lattice counts.  Arguments up to about 10^30 (u128).
 *
 *   gcc -O2 -o parity parity.c -lm
 *   ./parity g  Z        G(Z) = #{a<b : a b m^2 <= Z} and operation count
 *   ./parity pi x        pi(x) mod 2
 *   ./parity q  y        Q(y) mod 2 = M(y) mod 2
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>

typedef unsigned long long u64;
typedef unsigned __int128 u128;

static u128 OPS = 0;
static u128 ESEG = 0, EUNIT = 0, EVERT = 0; static int LOGDH = 0; static u64 LASTDX = 0, LASTDY = 0;

static u128 parse128(const char *s) {
    u128 v = 0;
    for (; *s; s++) if (*s >= '0' && *s <= '9') v = v * 10 + (u128)(*s - '0');
    return v;
}
static void print128(u128 v) {
    char buf[64]; int i = 63; buf[i] = 0;
    if (v == 0) { putchar('0'); return; }
    while (v) { buf[--i] = '0' + (int)(v % 10); v /= 10; }
    fputs(buf + i, stdout);
}
static u64 isqrt128(u128 n) {
    u64 r = (u64)sqrtl((long double)n);
    while ((u128)r * r > n) r--;
    while ((u128)(r + 1) * (r + 1) <= n) r++;
    return r;
}
static u64 icbrt128(u128 n) {
    u64 r = (u64)cbrtl((long double)n);
    while ((u128)r * r * r > n) r--;
    while ((u128)(r + 1) * (r + 1) * (r + 1) <= n) r++;
    return r;
}
static u64 iroot4_128(u128 n) {
    u64 r = (u64)sqrtl(sqrtl((long double)n));
    while ((u128)r * r * r * r > n) r--;
    while ((u128)(r + 1) * (r + 1) * (r + 1) * (r + 1) <= n) r++;
    return r;
}
static u64 irootk(u128 n, int k) {
    u64 r = (u64)powl((long double)n, 1.0L / k);
    for (;;) { u128 p = 1; int of = 0; for (int i = 0; i < k; i++) { p *= r; if (p > n) { of = 1; break; } } if (of) r--; else break; }
    for (;;) { u128 p = 1; int of = 0; for (int i = 0; i < k; i++) { p *= (r + 1); if (p > n) { of = 1; break; } } if (of) break; else r++; }
    return r;
}

/* ---- curves: kind 0 hyperbola y = Y/x, 1 inv_square b = Y/r^2, 2 sqrt_curve r = sqrt(Y/b) ---- */
static int KIND; static u128 YY;

static inline u64 fl(u64 x) {
    if (KIND == 0) return (u64)(YY / x);
    if (KIND == 1) return (u64)(YY / ((u128)x * x));
    return isqrt128(YY / x);
}
static inline int inside(u64 x, u64 y) {           /* y <= f(x) */
    OPS++;
    if (KIND == 0) return (u128)x * y <= YY;
    if (KIND == 1) return (u128)y * x * x <= YY;
    return (u128)y * y * x <= YY;
}
static inline int steeper(u64 x, u64 dx, u64 dy) { /* |f'(x)| > dy/dx */
    OPS++;
    if (KIND == 0) return YY * dx > (u128)dy * x * x;
    if (KIND == 1) return 2 * YY * dx > (u128)dy * x * x * x;
    return YY * dx * dx > (u128)4 * dy * dy * x * x * x;
}

static u64 *sdx = NULL, *sdy = NULL; static size_t scap = 0;
static void grow(void) { scap = scap ? 2 * scap : 1024; sdx = realloc(sdx, scap * sizeof(u64)); sdy = realloc(sdy, scap * sizeof(u64)); if (!sdx || !sdy) { fprintf(stderr, "out of memory\n"); exit(1); } }
static u128 hull_count(u64 x_lo, u64 x_hi) {
    if (x_hi < x_lo) return 0;
    u64 x = x_hi, y = fl(x) + 1;
    u128 total = 0;
    u64 lodx = 1, lody = 0;
    size_t sp = 0; if (!scap) grow();
    sdx[sp] = 0; sdy[sp] = 1; sp++;
    while (x > x_lo) {
        if (!inside(x - 1, y)) { total += y - 1; x--; EUNIT++; continue; }
        while (inside(x - sdx[sp - 1], y + sdy[sp - 1])) { sp--; lodx = sdx[sp]; lody = sdy[sp]; }
        for (;;) {
            u64 hdx = sdx[sp - 1], hdy = sdy[sp - 1];
            u64 mdx = lodx + hdx, mdy = lody + hdy;
            if (mdx > x - x_lo) break;
            if (!inside(x - mdx, y + mdy)) {
                if (sp >= scap) grow();
                sdx[sp] = mdx; sdy[sp] = mdy; sp++;
            } else {
                if (steeper(x - mdx, mdx, mdy)) break;
                /* run on the lo side: lo + k*hi inside and curve flatter at its end */
                u64 k = 1;
                #define OK(kk) ({ u64 ddx = lodx + (kk) * hdx, ddy = lody + (kk) * hdy; \
                                  (ddx <= x - x_lo) && inside(x - ddx, y + ddy) && !steeper(x - ddx, ddx, ddy); })
                while (OK(2 * k)) k *= 2;
                u64 a = k, b = 2 * k;
                while (b - a > 1) { u64 mid = (a + b) / 2; if (OK(mid)) a = mid; else b = mid; }
                lodx += a * hdx; lody += a * hdy;
            }
        }
        u64 hdx = sdx[sp - 1], hdy = sdy[sp - 1];
        if (hdx == 0 || hdx > x - x_lo) break;
        total += (u128)hdx * (y - 1) + (u128)(hdx - 1) * (hdy + 1) / 2;
        x -= hdx; y += hdy; ESEG++; if (hdx != LASTDX || hdy != LASTDY) { EVERT++; LASTDX = hdx; LASTDY = hdy; }
    }
    for (u64 c = x_lo; c <= x; c++) total += fl(c);
    OPS += x - x_lo + 1;
    return total;
}

static const int C1 = 2;

static u128 S_hyp(u128 Y, u64 s) {   /* sum_{x=1}^{s} Y//x, s <= sqrt Y */
    u64 xmin = C1 * icbrt128(2 * Y) + 1; if (xmin > s + 1) xmin = s + 1;
    u128 tot = 0;
    for (u64 x = 1; x < xmin; x++) tot += Y / x;
    OPS += xmin;
    if (xmin <= s) { KIND = 0; YY = Y; tot += hull_count(xmin, s); }
    return tot;
}
static u128 D(u128 Y) {
    if (Y == 0) return 0;
    u64 s = isqrt128(Y);
    return 2 * S_hyp(Y, s) - (u128)s * s;
}
static u128 T(u128 Y, u64 r1, u64 r2) {  /* sum_{r=r1}^{r2} Y//r^2 */
    if (r2 < r1) return 0;
    u64 rs = icbrt128(2 * Y);
    u128 tot = 0;
    u64 re = r2 < rs ? r2 : rs;
    if (re >= r1) { KIND = 1; YY = Y; tot += hull_count(r1, re); }
    u64 r0 = (r1 - 1 > rs) ? r1 - 1 : rs;
    if (r2 > r0) {
        u64 bc = (u64)(Y / ((u128)r2 * r2));
        u64 B = (u64)(Y / ((u128)(r0 + 1) * (r0 + 1)));
        tot += (u128)bc * (r2 - r0);
        if (B > bc) { KIND = 2; YY = Y; tot += hull_count(bc + 1, B) - (u128)(B - bc) * r0; }
    }
    return tot;
}
static u128 G(u128 Z) {
    u64 N = isqrt128(Z), R = iroot4_128(Z);
    u128 part1 = 0;
    for (u64 m = 1; m <= R; m++) part1 += D(Z / ((u128)m * m));
    u128 part2 = 0;
    for (u64 a = 1;; a++) {
        u64 rmax = N / a;
        if (rmax <= R) break;
        part2 += T(Z / a, R + 1, rmax) - (u128)a * (rmax - R);
    }
    u128 DN = D(N);
    u128 part3 = DN;
    for (u64 m = 1; m <= R; m++) part3 -= N / m;
    OPS += R;
    u128 H = part1 + 2 * part2 + part3;
    return (H - DN) / 2;
}
static u128 G_direct(u128 Z) {
    u128 tot = 0;
    u64 s = isqrt128(Z);
    for (u64 m = 1; m <= s; m++) {
        u128 Y = Z / ((u128)m * m); u64 t = isqrt128(Y);
        u128 d = 0; for (u64 x = 1; x <= t; x++) d += Y / x;
        d = 2 * d - (u128)t * t;
        tot += (d - t) / 2;
    }
    return tot;
}
static u128 S_sq(u128 Z) {
    u64 t = isqrt128(Z);
    if (Z < 2000) { u128 s = 0; for (u64 i = 1; i <= t; i++) s += Z / ((u128)i * i); return s; }
    return T(Z, 1, t);
}

/* towers */
static int tower(u128 x, int e, int leaf) {
    u128 p = 1; for (int i = 0; i < e; i++) { p *= 2; if (p > x) break; }
    if (p > x) {
        u128 v = leaf == 0 ? (x < 20000 ? G_direct(x) : G(x)) : S_sq(x);
        return (int)(v & 1);
    }
    int s = 0;
    for (u64 t = 1;; t++) {
        u128 te = 1; int of = 0;
        for (int i = 0; i < e; i++) { te *= t; if (te > x) { of = 1; break; } }
        if (of) break;
        s ^= tower(x / te, 2 * e, leaf);
    }
    return s;
}

#define LIM (1u << 20)
static unsigned char *sv; static unsigned *pitab;
static void build_small(void) {
    sv = calloc(LIM + 1, 1); pitab = calloc(LIM + 1, sizeof(unsigned));
    for (u64 i = 2; i <= LIM; i++) sv[i] = 1;
    for (u64 i = 2; i * i <= LIM; i++) if (sv[i]) for (u64 j = i * i; j <= LIM; j += i) sv[j] = 0;
    for (u64 i = 1; i <= LIM; i++) pitab[i] = pitab[i - 1] + sv[i];
}
static int pi_parity(u128 x) {
    if (x <= LIM) return pitab[(u64)x] & 1;
    int p = tower(x, 4, 0);
    for (int j = 2;; j++) {
        u128 pw = 1; int of = 0; for (int i = 0; i < j; i++) { pw *= 2; if (pw > x) { of = 1; break; } }
        if (of) break;
        p ^= pi_parity(irootk(x, j));
    }
    return p;
}

/* M(x) mod 3 (Theorem A mod 3, RESEARCH.md section 1): mu mod 3 has multiplicity 2 at k = 1, 3, 9, 27, ...
   so M(x) == #{a b (c c')^3 (d d')^9 ... <= x} (mod 3). Pairs (c <= c') are enumerated directly,
   weight 2 for c < c', the unit pair (a, b) is D(.) by the hull walk. Cost about x^{1/3} log^2 x. */
static u128 level3(u128 rem, int k) {
    if (k >= 120 || ((u128)1 << k) > rem) return D(rem);
    u64 lim = irootk(rem, k);
    u128 tot = 0;
    for (u64 c = 1; c <= lim; c++) {
        for (u64 d = c; (u128)c * d <= lim; d++) {
            u128 P = (u128)c * d, Pk = 1;
            for (int i = 0; i < k; i++) Pk *= P;
            tot += (d == c ? 1 : 2) * level3(rem / Pk, 3 * k);
        }
    }
    return tot;
}


/* ---------------- window parity (gapH19: C twin of winpar.py / locator.py) ----------------
 * PP(p, p+h] mod 2 = sum_{s squarefree} [D_half(x//s^2) - D_half(p//s^2)]  (mod 2), x = p + h,
 * D_half(N) = (D(N) - isqrt N)/2.  Rows s <= R = x^{1/4} directly where the floors differ;
 * rows s > R by the pair count T-differences, located by bisection when nonzero. */
static u128 D_half(u128 N) { if (N == 0) return 0;
    u128 e0 = ESEG, u0 = EUNIT, o0 = OPS, v0 = EVERT; LASTDX = LASTDY = 0;
    u128 v = (D(N) - isqrt128(N)) / 2;
    if (LOGDH) { printf("DH "); print128(N); printf(" %llu %llu %llu %llu\n", (unsigned long long)(ESEG - e0), (unsigned long long)(EUNIT - u0), (unsigned long long)(OPS - o0), (unsigned long long)(EVERT - v0)); }
    return v; }

static unsigned char *sqf = NULL; static u64 sqf_R = 0;
static void sqfree_table(u64 R) {
    if (sqf && sqf_R >= R) return;
    free(sqf); sqf = malloc(R + 1); memset(sqf, 1, R + 1); sqf_R = R;
    for (u64 q = 2; q * q <= R; q++) for (u64 m = q * q; m <= R; m += q * q) sqf[m] = 0;
}
static int is_sqfree(u64 s) { for (u64 q = 2; q * q <= s; q++) if (s % (q * q) == 0) return 0; return 1; }

static u128 pair_cnt_inner(u64 a, u64 b);
static u128 WP, WX; static u128 PCV = 0, PCS = 0, PCO = 0, PCN = 0;
static u128 pair_cnt(u64 a, u64 b) {   /* #{(s,m): a < s <= b, s^2 m in (p, x]} */
    if (b <= a) return 0;
    u128 v0 = EVERT, e0 = ESEG, o0 = OPS; PCN++;
    u128 res = pair_cnt_inner(a, b); PCV += EVERT - v0; PCS += ESEG - e0; PCO += OPS - o0; return res; }
static u128 pair_cnt_inner(u64 a, u64 b) {
    if (b <= a) return 0;
    u64 sx = isqrt128(WX), sp = isqrt128(WP);
    u128 t1 = T(WX, a + 1, b < sx ? b : sx), t2 = T(WP, a + 1, b < sp ? b : sp);
    return t1 - t2;
}
static u128 WTOT; static u64 NBIG;
static void locate_big(u64 a, u64 b) {
    u128 c = pair_cnt(a, b);
    if (c == 0) return;
    if (b - a == 1) {
        NBIG++;
        if (is_sqfree(b)) WTOT += D_half(WX / ((u128)b * b)) - D_half(WP / ((u128)b * b));
        return;
    }
    u64 mid = a + (b - a) / 2;
    locate_big(a, mid); locate_big(mid, b);
}
static u64 WROWS;
static int window_parity(u128 p, u128 h) {   /* PP(p, p+h] mod 2 */
    u128 x = p + h; u64 R = iroot4_128(x);
    sqfree_table(R);
    WTOT = 0; WROWS = 0; NBIG = 0; WP = p; WX = x;
    for (u64 s = 1; s <= R; s++) {
        if (!sqf[s]) continue;
        u128 s2 = (u128)s * s, N2 = x / s2, N1 = p / s2;
        if (N2 == N1) continue;
        WROWS++;
        WTOT += D_half(N2) - D_half(N1);
    }
    OPS += R;
    u128 C = pair_cnt(R, isqrt128(x));
    if (C) locate_big(R, isqrt128(x));
    return (int)(WTOT & 1);
}

/* locator, variant b: z-rough offsets; each window between consecutive rough offsets holds one rough integer */
static int *SMALL = 0; static int NSMALL = 0;  /* primes <= z */
static void build_wheel(int z) {
    char *c = calloc(z + 1, 1); SMALL = malloc(sizeof(int) * (z + 2)); NSMALL = 0;
    for (int i = 2; i <= z; i++) { if (c[i]) continue; SMALL[NSMALL++] = i; for (long j = (long)i * i; j <= z; j += i) c[j] = 1; }
    free(c);
}
static int rough(u128 n) { for (int i = 0; i < NSMALL; i++) if (n % (u64)SMALL[i] == 0) return 0; return 1; }
static int small_pp(u128 n) {   /* n a power (>= 1) of a prime <= z ? */
    for (int i = 0; i < NSMALL; i++) if (n % (u64)SMALL[i] == 0) { u128 m = n; while (m % (u64)SMALL[i] == 0) m /= SMALL[i]; return m == 1; }
    return 0;
}
static int perfect_power(u128 n) {
    for (int e = 2; e < 70; e++) {
        u64 r = irootk(n, e); if (r < 2) break;
        u128 pw = 1; for (int i = 0; i < e; i++) pw *= r;
        if (pw == n) return 1;
    }
    return 0;
}
static u64 QUERIES = 0;
static int par_clean(u128 a, u128 h) {   /* PP(a, a+h] mod 2 with the powers of primes <= z removed */
    QUERIES++;
    int v = window_parity(a, h);
    for (u128 n = a + 1; n <= a + h; n++) if (small_pp(n)) v ^= 1;
    return v;
}
static u128 next_prime_b(u128 p) {
    u128 prev = 0, d = 0;
    for (;;) {
        d++;
        if (!rough(p + d)) continue;
        if (par_clean(p + prev, d - prev)) { if (!perfect_power(p + d)) return p + d; }
        prev = d;
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: parity g|pi|q|m3|win|next N [h|z]\n"); return 1; }
    u128 n = parse128(argv[2]);
    clock_t t0 = clock();
    if (!strcmp(argv[1], "g")) {
        u128 g = G(n); print128(g); printf("  ops="); print128(OPS);
        if (argc > 3) { u128 d = G_direct(n); printf("  direct="); print128(d); printf("  equal=%d", g == d); }
    } else if (!strcmp(argv[1], "pi")) {
        build_small(); int p = pi_parity(n); printf("pi(%s) mod 2 = %d  ops=", argv[2], p); print128(OPS);
    } else if (!strcmp(argv[1], "q")) {
        int p = tower(n, 4, 1); printf("Q(%s) mod 2 = %d  ops=", argv[2], p); print128(OPS);

    } else if (!strcmp(argv[1], "win")) {          /* win p h */
        u128 h = parse128(argv[3]);
        int v = window_parity(n, h);
        printf("PP(%s, +%s] mod 2 = %d  rows=%llu nbig=%llu ops=", argv[2], argv[3], v, (unsigned long long)WROWS, (unsigned long long)NBIG); print128(OPS);
    } else if (!strcmp(argv[1], "next")) {         /* next p [z]: next prime after p (p any integer) */
        int z = 31; if (argc > 3) z = atoi(argv[3]); build_wheel(z);
        u128 q = next_prime_b(n);
        printf("next(%s) = ", argv[2]); print128(q); printf("  queries=%llu ops=", (unsigned long long)QUERIES); print128(OPS);
    } else if (!strcmp(argv[1], "nextlog")) {      /* nextlog p [z]: as next, with one DH line per D_half call */
        int z = argc > 3 ? atoi(argv[3]) : 31; build_wheel(z); LOGDH = 1;
        clock_t t0 = clock();
        u128 q = next_prime_b(n);
        printf("NEXT "); print128(q); printf(" queries=%llu eseg=%llu eunit=%llu evert=%llu pcv=%llu pcs=%llu pco=%llu pcn=%llu ops=", (unsigned long long)QUERIES, (unsigned long long)ESEG, (unsigned long long)EUNIT, (unsigned long long)EVERT, (unsigned long long)PCV, (unsigned long long)PCS, (unsigned long long)PCO, (unsigned long long)PCN); print128(OPS);
        printf(" sec=%.3f\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    } else if (!strcmp(argv[1], "dh")) {           /* dh N: one D_half with edge counts */
        LOGDH = 1; D_half(n);
    } else if (!strcmp(argv[1], "m3")) {
        u128 N3 = level3(n, 3); printf("M(%s) mod 3 = %d  ops=", argv[2], (int)(N3 % 3)); print128(OPS);
    }
    printf("  time=%.1fs\n", (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
