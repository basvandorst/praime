#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint32_t *irr[32];
static uint64_t nirr[32];

static uint64_t clmul(uint64_t a, uint64_t b) {
    uint64_t r = 0;
    while (b) { if (b & 1) r ^= a; a <<= 1; b >>= 1; }
    return r;
}

static void mark_bytes(uint8_t *a, int n, uint64_t p, int d, uint8_t add, uint8_t flag) {
    int e = n - d;
    uint64_t m = p << e, top = 1ULL << n, cnt = 1ULL << e;
    for (uint64_t g = 0;;) {
        uint64_t idx = m ^ top;
        a[idx] = (uint8_t)((a[idx] + add) | flag);
        if (++g == cnt) break;
        m ^= p << __builtin_ctzll(g);
    }
}

static void mark_bits(uint64_t *b, int n, uint64_t p, int d) {
    int e = n - d;
    uint64_t m = p << e, top = 1ULL << n, cnt = 1ULL << e;
    for (uint64_t g = 0;;) {
        uint64_t idx = m ^ top;
        b[idx >> 6] |= 1ULL << (idx & 63);
        if (++g == cnt) break;
        m ^= p << __builtin_ctzll(g);
    }
}

static int64_t HP[40];
static int64_t HS[34][34], HI[34][34], HM[34][34], HQ[34][34], H2[34][34], H3[34][34];

static void emit(int n, uint64_t sqf) {
    for (int w = 0; w <= n + 1; w++)
        for (int b = 0; b <= n; b++) {
            if (HS[w][b]) printf("%d S %d %d %lld\n", n, w, b, (long long)HS[w][b]);
            if (HI[w][b]) printf("%d I %d %d %lld\n", n, w, b, (long long)HI[w][b]);
            if (HM[w][b]) printf("%d M %d %d %lld\n", n, w, b, (long long)HM[w][b]);
            if (H2[w][b]) printf("%d P2 %d %d %lld\n", n, w, b, (long long)H2[w][b]);
            if (H3[w][b]) printf("%d P3 %d %d %lld\n", n, w, b, (long long)H3[w][b]);
            if (HQ[w][b]) printf("%d Q %d %d %lld\n", n, w, b, (long long)HQ[w][b]);
        }
    for (int i = 0; i <= n; i++) printf("%d POS %d %lld\n", n, i, (long long)HP[i]);
    printf("%d T %llu\n", n, (unsigned long long)sqf);
    fflush(stdout);
}

int main(int argc, char **argv) {
    int nlo = atoi(argv[1]), nhi = atoi(argv[2]), mumax = atoi(argv[3]);
    for (int n = 1; n <= nhi; n++) {
        uint64_t size = 1ULL << n;
        if (n > nhi / 2 + 1 && n < nlo && n > mumax) continue;
        memset(HS, 0, sizeof HS); memset(HP, 0, sizeof HP); memset(HI, 0, sizeof HI); memset(HM, 0, sizeof HM); memset(HQ, 0, sizeof HQ); memset(H2, 0, sizeof H2); memset(H3, 0, sizeof H3);
        int keep = n < mumax || n <= nhi / 2 + 1;
        if (n <= mumax) {
            uint8_t *a = calloc(size, 1);
            for (int d = 1; d < n; d++)
                for (uint64_t k = 0; k < nirr[d]; k++) mark_bytes(a, n, irr[d][k], d, 1, 0);
            for (int d = 1; 2 * d <= n; d++)
                for (uint64_t k = 0; k < nirr[d]; k++) mark_bytes(a, n, clmul(irr[d][k], irr[d][k]), 2 * d, 0, 0x80);
            uint64_t c = 0, sqf = 0;
            for (uint64_t i = 0; i < size; i++) if (a[i] == 0) c++;
            nirr[n] = c;
            irr[n] = malloc(c * 4 + 4);
            c = 0;
            for (uint64_t i = 0; i < size; i++) {
                uint64_t x = i | size;
                uint8_t v = a[i];
                int w = __builtin_popcountll(x), b = __builtin_popcountll(x & (x >> 1));
                if (v == 0) { irr[n][c++] = (uint32_t)x; HI[w][b]++; for (uint64_t y = x; y; y &= y - 1) HP[__builtin_ctzll(y)]++; }
                if ((x & 1) && (w & 1)) HS[w][b]++;
                if ((x & 1) && (w & 1) && v == 2) H2[w][b]++;
                if ((x & 1) && (w & 1) && v == 3) H3[w][b]++;
                if (!(v & 0x80)) { sqf++; HQ[w][b]++; HM[w][b] += (v == 0 || (v & 1)) ? -1 : 1; }
            }
            free(a);
            if (n >= nlo) emit(n, sqf);
        } else {
            uint64_t *bm = calloc(size / 64 + 1, 8);
            for (int d = 1; 2 * d <= n; d++)
                for (uint64_t k = 0; k < nirr[d]; k++) mark_bits(bm, n, irr[d][k], d);
            uint64_t c = 0;
            for (uint64_t i = 0; i < size; i++) {
                uint64_t x = i | size;
                int w = __builtin_popcountll(x), b = __builtin_popcountll(x & (x >> 1));
                if ((x & 1) && (w & 1)) HS[w][b]++;
                if (!((bm[i >> 6] >> (i & 63)) & 1)) { c++; HI[w][b]++; for (uint64_t y = x; y; y &= y - 1) HP[__builtin_ctzll(y)]++; }
            }
            nirr[n] = c;
            if (keep) {
                irr[n] = malloc(c * 4 + 4);
                c = 0;
                for (uint64_t i = 0; i < size; i++)
                    if (!((bm[i >> 6] >> (i & 63)) & 1)) irr[n][c++] = (uint32_t)(i | size);
            }
            free(bm);
            if (n >= nlo) emit(n, 0);
        }
        if (!keep) { free(irr[n]); irr[n] = 0; }
    }
    return 0;
}
