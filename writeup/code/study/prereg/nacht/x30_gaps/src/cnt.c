#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
#define NQ 8
static const int QP[NQ] = {3,4,5,7,8,9,11,16};
#define NT 3
static const int QT[NT] = {3,4,5};
#define MODR 55440
static u64 P[NQ][16][16];
static u64 T[NT][5][5][5];
static uint8_t RQ[NQ][MODR];

static void mark(u64 *bits, u64 nbits, u64 S0, u64 p, u64 *start) {
    u64 m;
    if (start) m = *start;
    else {
        u64 lo = S0 > p * p ? S0 : p * p;
        m = ((lo + p - 1) / p) * p;
        if (!(m & 1)) m += p;
    }
    u64 j = (m - S0) / 2;
    for (; j < nbits; j += p) bits[j >> 6] |= 1ULL << (j & 63);
    if (start) *start = S0 + 2 * j;
}

static u64 isqrt_ceil(u64 n) {
    u64 r = (u64)sqrtl((long double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r + 1;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: cnt lo hi\n"); return 1; }
    u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10);
    for (int k = 0; k < NQ; k++) for (int r = 0; r < MODR; r++) RQ[k][r] = (uint8_t)(r % QP[k]);
    u64 sq = isqrt_ceil(hi);
    u64 sq2 = isqrt_ceil(sq);
    uint8_t *sm = calloc(sq2 + 1, 1);
    u64 *small = malloc(sizeof(u64) * (sq2 + 1));
    int ns = 0;
    for (u64 i = 3; i <= sq2; i += 2) {
        if (sm[i]) continue;
        small[ns++] = i;
        for (u64 j = i * i; j <= sq2; j += 2 * i) sm[j] = 1;
    }
    free(sm);
    u64 nbb = sq / 2 + 1;
    u64 *base = calloc(nbb / 64 + 2, 8);
    const u64 CH = 1ULL << 21;
    u64 *nxt = malloc(sizeof(u64) * (ns + 1));
    for (int i = 0; i < ns; i++) nxt[i] = 0;
    for (u64 c0 = 0; c0 < nbb; c0 += CH) {
        u64 len = nbb - c0 < CH ? nbb - c0 : CH;
        u64 S0 = 2 * c0 + 1;
        for (int i = 0; i < ns; i++) {
            u64 p = small[i];
            if (!nxt[i]) { u64 m = p * p; nxt[i] = m; }
            if (nxt[i] < S0) continue;
            u64 j = (nxt[i] - S0) / 2;
            u64 *w = base + c0 / 64;
            for (; j < len; j += p) w[j >> 6] |= 1ULL << (j & 63);
            nxt[i] = S0 + 2 * j;
        }
    }
    base[0] |= 1ULL;
    u64 cut = 1ULL << 22;
    u64 nsm = 0;
    for (u64 i = 1; i < nbb && 2 * i + 1 < cut; i++) if (!(base[i >> 6] >> (i & 63) & 1)) nsm++;
    u64 *sp = malloc(sizeof(u64) * (nsm + 1));
    u64 *spn = malloc(sizeof(u64) * (nsm + 1));
    nsm = 0;
    for (u64 i = 1; i < nbb && 2 * i + 1 < cut; i++) if (!(base[i >> 6] >> (i & 63) & 1)) sp[nsm++] = 2 * i + 1;
    const u64 SEG = 1ULL << 30;
    u64 *seg = malloc(SEG / 8);
    u64 pc = 0, np = 0, last = 0;
    int r1 = -1, r2 = -1;
    if (lo <= 2 && hi > 2) { pc++; last = 2; }
    u64 s = (lo & ~1ULL) + 1;
    if (s < 3) s = 3;
    for (u64 S0 = s; S0 < hi; S0 += 2 * SEG) {
        u64 nbits = (hi - S0 + 1) / 2;
        if (nbits > SEG) nbits = SEG;
        memset(seg, 0, (nbits + 63) / 64 * 8);
        for (u64 k = 0; k < nsm; k++) {
            u64 p = sp[k];
            if (p * p >= S0 + 2 * nbits) { spn[k] = 0; continue; }
            u64 l2 = S0 > p * p ? S0 : p * p;
            u64 m = ((l2 + p - 1) / p) * p;
            if (!(m & 1)) m += p;
            spn[k] = m;
        }
        for (u64 c0 = 0; c0 < nbits; c0 += CH) {
            u64 len = nbits - c0 < CH ? nbits - c0 : CH;
            u64 C0 = S0 + 2 * c0;
            u64 *w = seg + c0 / 64;
            for (u64 k = 0; k < nsm; k++) {
                if (!spn[k]) continue;
                u64 p = sp[k];
                u64 j = (spn[k] - C0) / 2;
                for (; j < len; j += p) w[j >> 6] |= 1ULL << (j & 63);
                spn[k] = C0 + 2 * j;
            }
        }
        u64 segend = S0 + 2 * nbits;
        for (u64 wi = 0; wi * 64 < nbb; wi++) {
            u64 w = ~base[wi];
            while (w) {
                int b = __builtin_ctzll(w);
                w &= w - 1;
                u64 i = wi * 64 + b;
                if (i >= nbb) break;
                u64 p = 2 * i + 1;
                if (p < cut) continue;
                if (p > sq) break;
                if (p * p >= segend) continue;
                mark(seg, nbits, S0, p, 0);
            }
        }
        if (nbits % 64) seg[nbits / 64] |= ~0ULL << (nbits % 64);
        uint32_t rb = (uint32_t)(S0 % MODR);
        for (u64 wi = 0; wi < (nbits + 63) / 64; wi++) {
            u64 w = ~seg[wi];
            while (w) {
                int b = __builtin_ctzll(w);
                w &= w - 1;
                u64 j = wi * 64 + b;
                u64 n = S0 + 2 * j;
                if (n < lo || n >= hi) continue;
                pc++;
                last = n;
                if (n <= 13) continue;
                int r = (int)((rb + (uint32_t)((2 * j) % MODR)) % MODR);
                if (r1 >= 0) {
                    np++;
                    for (int k = 0; k < NQ; k++) P[k][RQ[k][r1]][RQ[k][r]]++;
                    if (r2 >= 0) for (int k = 0; k < NT; k++) T[k][RQ[k][r2]][RQ[k][r1]][RQ[k][r]]++;
                }
                r2 = r1; r1 = r;
            }
        }
    }
    printf("B %llu primes %llu pairs %llu lastprime %llu\n", (unsigned long long)hi, (unsigned long long)pc, (unsigned long long)np, (unsigned long long)last);
    for (int k = 0; k < NQ; k++) {
        int q = QP[k];
        printf("P %d", q);
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) if (P[k][a][b]) printf(" %d,%d:%llu", a, b, (unsigned long long)P[k][a][b]);
        printf("\n");
    }
    for (int k = 0; k < NT; k++) {
        int q = QT[k];
        printf("T %d", q);
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++) if (T[k][a][b][c]) printf(" %d,%d,%d:%llu", a, b, c, (unsigned long long)T[k][a][b][c]);
        printf("\n");
    }
    return 0;
}
