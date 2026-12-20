#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

#define L 24
#define B0 0.8328783849270937

static uint64_t clmul(uint64_t a, uint64_t b) {
    uint64_t r = 0;
    while (b) { if (b & 1) r ^= a; a <<= 1; b >>= 1; }
    return r;
}

static float *f;
static double S(uint64_t h) {
    if (h & 1) return 0;
    if (__builtin_popcountll(h) & 1) return 0;
    if (h >> L) return 4.0;
    return 4.0 * B0 * f[h];
}

int main(void) {
    uint64_t size = 1ULL << L;
    f = malloc(size * sizeof(float));
    uint8_t *mk = calloc(size, 1);
    for (uint64_t i = 0; i < size; i++) f[i] = 1;
    for (uint64_t x = 2; x < size; x++) {
        if (mk[x]) continue;
        int d = 63 - __builtin_clzll(x);
        float fac = d >= 2 ? (float)(((double)(1ULL << d) - 1) / ((double)(1ULL << d) - 2)) : 1.0f;
        uint64_t cmax = 1ULL << (L - d);
        uint64_t m = 0;
        for (uint64_t c = 1; c < cmax; c++) {
            m ^= x << __builtin_ctzll(c);
            uint64_t gc = c ^ (c >> 1);
            (void)gc;
            if (m != x) mk[m] = 1;
            f[m] *= fac;
        }
    }
    int ks[] = {8, 10, 12};
    for (int ki = 0; ki < 3; ki++) {
        int k = ks[ki];
        uint64_t K = 1ULL << k;
        uint64_t ss[] = {K / 2, K / 4, 3 * K / 4};
        for (int si = 0; si < 3; si++) {
            uint64_t s0 = ss[si];
            double w1 = 0, w2 = 0;
            for (uint64_t u = s0; u < K; u++) for (uint64_t u2 = s0; u2 < K; u2++) if (u != u2) w1 += S(u ^ u2) - 1;
            for (uint64_t v = 0; v < s0; v++) for (uint64_t v2 = 0; v2 < s0; v2++) if (v != v2) w2 += S(v ^ v2) - 1;
            for (int r = 0; r + k + 1 <= 23 && r <= 12; r++) {
                uint64_t h0 = K * ((1ULL << (r + 1)) - 1);
                double cr = 0;
                for (uint64_t u = s0; u < K; u++) for (uint64_t v = 0; v < s0; v++) cr += S(h0 ^ u ^ v) - 1;
                printf("W %d %llu %d %.8f\n", k, (unsigned long long)s0, r, (w1 + w2 + 2 * cr) / K);
            }
        }
    }
    return 0;
}
