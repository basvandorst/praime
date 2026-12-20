#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>

static uint32_t *irr[20];
static uint64_t nirr[20];

static void mark_bits(uint64_t *b, int n, uint64_t p, int d) {
    int e = n - d;
    uint64_t top = 1ULL << n;
    uint64_t m = p ^ (p << e);
    uint64_t cnt = e >= 1 ? 1ULL << (e - 1) : 1;
    for (uint64_t g = 0;;) {
        uint64_t idx = (m ^ top) >> 1;
        b[idx >> 6] |= 1ULL << (idx & 63);
        if (++g >= cnt) break;
        m ^= p << (1 + __builtin_ctzll(g));
    }
}

static int64_t HW[40], HB[40], HP[40];
static int64_t HC[1024];
static int64_t HF[14][8192];
static const int KS[6] = {3, 5, 7, 9, 11, 13};

int main(int argc, char **argv) {
    int n = atoi(argv[1]);
    int half = n / 2;
    for (int d = 1; d <= half; d++) {
        uint64_t size = 1ULL << d;
        uint32_t *list = malloc(size * 4);
        uint64_t c = 0;
        for (uint64_t f = size; f < 2 * size; f++) {
            int ok = 1;
            for (int e = 1; 2 * e <= d && ok; e++)
                for (uint64_t k = 0; k < nirr[e] && ok; k++) {
                    uint64_t p = irr[e][k], r = f;
                    for (int s = d - e; s >= 0; s--) if ((r >> (s + e)) & 1) r ^= p << s;
                    if (r == 0) ok = 0;
                }
            if (ok) list[c++] = (uint32_t)f;
        }
        irr[d] = list; nirr[d] = c;
    }
    uint64_t words = (1ULL << (n - 1)) / 64 + 1;
    uint64_t *bm = calloc(words, 8);
    if (!bm) { fprintf(stderr, "alloc\n"); return 1; }
    for (int d = 1; d <= half; d++)
        for (uint64_t k = 0; k < nirr[d]; k++) {
            uint64_t p = irr[d][k];
            if (p == 2) continue;
            mark_bits(bm, n, p, d);
        }
    uint64_t top = 1ULL << n, total = 0;
    for (uint64_t idx = 0; idx < (1ULL << (n - 1)); idx++) {
        if ((bm[idx >> 6] >> (idx & 63)) & 1) continue;
        uint64_t f = top | (idx << 1) | 1;
        int w = __builtin_popcountll(f);
        if (!(w & 1)) continue;
        total++;
        HW[w]++;
        HB[__builtin_popcountll(f & (f >> 1))]++;
        for (uint64_t y = f; y; y &= y - 1) HP[__builtin_ctzll(y)]++;
        HC[f & 1023]++;
        for (int j = 0; j < 6; j++) {
            int k = KS[j];
            uint64_t r = 0, y = f, mask = (1ULL << k) - 1;
            while (y) { r ^= y & mask; y >>= k; }
            HF[k][r]++;
        }
    }
    printf("%d N %llu\n", n, (unsigned long long)total);
    for (int i = 0; i <= n + 1; i++) if (HW[i]) printf("%d W %d %lld\n", n, i, (long long)HW[i]);
    for (int i = 0; i <= n; i++) if (HB[i]) printf("%d B %d %lld\n", n, i, (long long)HB[i]);
    for (int i = 0; i <= n; i++) printf("%d POS %d %lld\n", n, i, (long long)HP[i]);
    for (int i = 0; i < 1024; i++) if (HC[i]) printf("%d C %d %lld\n", n, i, (long long)HC[i]);
    for (int j = 0; j < 6; j++) {
        int k = KS[j];
        for (int r = 0; r < (1 << k); r++) if (HF[k][r]) printf("%d F%d %d %lld\n", n, k, r, (long long)HF[k][r]);
    }
    return 0;
}
