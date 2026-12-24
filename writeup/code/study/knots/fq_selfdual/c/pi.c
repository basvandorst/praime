// Pi(n,d) over F_3[t]: sum over monic squarefree g of degree d of [S_g(n)^2 - I_n(g)], S_g(n) = sum over monic irreducible f of degree n of (f/g).
// Bitsliced F_3 polynomials: p1 = bits with coefficient 1, p2 = bits with coefficient 2. Degree <= 62.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <time.h>
typedef struct { uint64_t a, b; } P;   // a: coeff 1 mask, b: coeff 2 mask
static inline P add(P x, P y) { P r; r.a = (x.a & ~y.a & ~y.b) | (~x.a & ~x.b & y.a) | (x.b & y.b); r.b = (x.b & ~y.a & ~y.b) | (~x.a & ~x.b & y.b) | (x.a & y.a); return r; }
static inline P neg(P x) { P r = { x.b, x.a }; return r; }
static inline P shl(P x, int s) { P r = { x.a << s, x.b << s }; return r; }
static inline int deg(P x) { uint64_t m = x.a | x.b; return m ? 63 - __builtin_clzll(m) : -1; }
static inline int iszero(P x) { return (x.a | x.b) == 0; }
static inline P pmod(P x, P g) { int dg = deg(g); for (;;) { int dx = deg(x); if (dx < dg) return x; int s = dx - dg; if ((x.a >> dx) & 1) x = add(x, shl(neg(g), s)); else x = add(x, shl(g, s)); } }
// make monic: multiply by inverse of leading coefficient (1 -> same, 2 -> negate)
static inline P monic(P x) { int d = deg(x); if (d < 0) return x; return ((x.b >> d) & 1) ? neg(x) : x; }
static inline int jacobi(P a, P g) {  // (a/g), g monic of positive degree
    int s = 1; a = pmod(a, g);
    for (;;) {
        if (iszero(a)) return 0;
        int da = deg(a), dg = deg(g);
        if (da == 0) { int c2 = (a.b & 1) != 0; return (c2 && (dg & 1)) ? -s : s; }
        if ((a.b >> da) & 1) { if (dg & 1) s = -s; a = neg(a); }   // leading coefficient 2: chi2(2) = -1
        if ((da & 1) && (dg & 1)) s = -s;                           // reciprocity, (q-1)/2 = 1
        P t = pmod(g, a); g = a; a = t;
    }
}
static inline P deriv(P x) { // coefficient i*a_i mod 3: i%3==1 keep, i%3==2 negate, i%3==0 zero; then shift down by 1
    uint64_t keep = 0, negm = 0; for (int i = 1; i < 63; i++) { if (i % 3 == 1) keep |= 1ULL << i; else if (i % 3 == 2) negm |= 1ULL << i; }
    P r; r.a = ((x.a & keep) | (x.b & negm)) >> 1; r.b = ((x.b & keep) | (x.a & negm)) >> 1; return r;
}
static int squarefree(P g) { P a = g, b = monic(deriv(g)); while (!iszero(b)) { P t = pmod(a, b); a = b; b = monic(t); } return deg(a) == 0; }
static P from_int(uint64_t idx, int d) { // monic of degree d from base-3 digits of idx
    P r = { 1ULL << d, 0 }; for (int i = 0; i < d; i++) { int c = idx % 3; idx /= 3; if (c == 1) r.a |= 1ULL << i; else if (c == 2) r.b |= 1ULL << i; } return r; }
static uint64_t pw3(int d) { uint64_t r = 1; while (d--) r *= 3; return r; }
// irreducibles of degree n by trial division with irreducibles of degree <= n/2 (built recursively)
static P *irr[32]; static int nirr[32];
static void build_irr(int n) {
    uint64_t N = pw3(n); P *out = malloc(sizeof(P) * (N / n + 8)); int cnt = 0;
    for (uint64_t i = 0; i < N; i++) { P f = from_int(i, n); int ok = 1;
        for (int d = 1; d <= n / 2 && ok; d++) for (int j = 0; j < nirr[d]; j++) if (iszero(pmod(f, irr[d][j]))) { ok = 0; break; }
        if (ok) out[cnt++] = f; }
    irr[n] = out; nirr[n] = cnt;
}
int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pi n d [d2 ...]\n"); return 1; }
    int n = atoi(argv[1]); for (int d = 1; d <= n; d++) build_irr(d);
    // check counts
    fprintf(stderr, "I_n for n=1..%d:", n); for (int d = 1; d <= n; d++) fprintf(stderr, " %d", nirr[d]); fprintf(stderr, "\n");
    for (int ai = 2; ai < argc; ai++) {
        int d = atoi(argv[ai]); clock_t t0 = clock(); uint64_t N = pw3(d); long long Pi = 0, S2 = 0, D = 0, ng = 0; __int128 dummy = 0;
        P *F = irr[n]; int I = nirr[n];
        #pragma omp parallel for reduction(+:Pi,S2,D,ng) schedule(dynamic, 64)
        for (uint64_t i = 0; i < N; i++) { P g = from_int(i, d); if (!squarefree(g)) continue; long long s = 0, c = 0;
            for (int j = 0; j < I; j++) { int v = jacobi(F[j], g); s += v; c += (v != 0); }
            S2 += s * s; D += c; Pi += s * s - c; ng++; }
        (void)dummy;
        double dt = (double)(clock() - t0) / CLOCKS_PER_SEC;
        printf("q=3 n=%d d=%d #g=%lld I_n=%d | sum S^2 = %lld, D = %lld, Pi = %lld | cpu %.1f s\n", n, d, ng, I, S2, D, Pi, dt); fflush(stdout);
    }
    return 0;
}
