#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
#define HMAX 4000
#define JM 51
static u64 HIST[HMAX/2+1], J[JM][JM];
static u64 C_ng, C_s1, C_s2, C_nt, C_a1, C_b1, C_a2, C_b2, C_ab, C_eq;
static void flush_chunk(u64 S0) {
    printf("C %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu\n", (unsigned long long)S0, (unsigned long long)C_ng, (unsigned long long)C_s1, (unsigned long long)C_s2, (unsigned long long)C_nt, (unsigned long long)C_a1, (unsigned long long)C_b1, (unsigned long long)C_a2, (unsigned long long)C_b2, (unsigned long long)C_ab, (unsigned long long)C_eq);
    C_ng = C_s1 = C_s2 = C_nt = C_a1 = C_b1 = C_a2 = C_b2 = C_ab = C_eq = 0;
}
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
    u64 g1 = 0;
    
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
        for (u64 wi = 0; wi < (nbits + 63) / 64; wi++) {
            u64 w = ~seg[wi];
            while (w) {
                int b = __builtin_ctzll(w);
                w &= w - 1;
                u64 j = wi * 64 + b;
                u64 n = S0 + 2 * j;
                if (n < lo || n >= hi) continue;
                pc++;
                if (last) {
                    u64 g = n - last;
                    np++;
                    if (g < HMAX) HIST[g / 2]++; else HIST[HMAX / 2]++;
                    C_ng++; C_s1 += g; C_s2 += g * g;
                    if (g1) {
                        if (g1 < 2 * JM && g < 2 * JM) J[g1 / 2][g / 2]++;
                        C_nt++; C_a1 += g1; C_b1 += g; C_a2 += g1 * g1; C_b2 += g * g; C_ab += g1 * g; C_eq += g1 == g;
                    }
                    g1 = g;
                }
                last = n;
            }
        }
        flush_chunk(S0);
    }
    printf("B %llu primes %llu pairs %llu lastprime %llu\n", (unsigned long long)hi, (unsigned long long)pc, (unsigned long long)np, (unsigned long long)last);
    printf("H");
    for (int i = 0; i <= HMAX / 2; i++) if (HIST[i]) printf(" %d:%llu", 2 * i, (unsigned long long)HIST[i]);
    printf("\n");
    for (int a = 1; a < JM; a++) { printf("J %d", 2 * a); for (int c = 1; c < JM; c++) printf(" %llu", (unsigned long long)J[a][c]); printf("\n"); }
    return 0;
}
