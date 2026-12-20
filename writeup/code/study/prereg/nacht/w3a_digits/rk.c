#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint32_t *irr[32];
static uint64_t nirr[32];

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

static int64_t H[33][33];

int main(int argc, char **argv) {
    int n = atoi(argv[1]), K = atoi(argv[2]);
    for (int d = 1; d <= K; d++) {
        uint64_t size = 1ULL << d;
        uint64_t *bm = calloc(size / 64 + 1, 8);
        for (int e = 1; 2 * e <= d; e++)
            for (uint64_t k = 0; k < nirr[e]; k++) mark_bits(bm, d, irr[e][k], e);
        irr[d] = malloc(size * 4);
        for (uint64_t i = 0; i < size; i++)
            if (!((bm[i >> 6] >> (i & 63)) & 1)) irr[d][nirr[d]++] = (uint32_t)(i | size);
        free(bm);
    }
    uint64_t size = 1ULL << n;
    uint64_t *bm = calloc(size / 64 + 1, 8);
    for (int d = 1; d <= K; d++) {
        for (uint64_t k = 0; k < nirr[d]; k++) mark_bits(bm, n, irr[d][k], d);
        memset(H, 0, sizeof H);
        for (uint64_t i = 0; i < size; i++) {
            if ((bm[i >> 6] >> (i & 63)) & 1) continue;
            uint64_t x = i | size;
            H[__builtin_popcountll(x)][__builtin_popcountll(x & (x >> 1))]++;
        }
        for (int w = 0; w <= n + 1; w++)
            for (int b = 0; b <= n; b++)
                if (H[w][b]) printf("%d R%d %d %d %lld\n", n, d, w, b, (long long)H[w][b]);
    }
    return 0;
}
