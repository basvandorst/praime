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
    double T = 0;
    uint64_t done = 1;
    for (int k = 1; k <= L; k++) {
        uint64_t lim = 1ULL << k;
        for (uint64_t h = done; h < lim; h++) T += S(h);
        done = lim;
        printf("T %d %.10f\n", k, T);
    }
    for (int d = 1; d < 4096; d++) {
        int b = 64 - __builtin_clzll((uint64_t)d);
        uint64_t M = 1ULL << b;
        double acc = 0;
        for (uint64_t x = 0; x < M; x++) {
            uint64_t s = x + d;
            if (s < M) { acc += S(x ^ s); continue; }
            uint64_t lo = x ^ (s - M);
            for (int r = 0; r < 40; r++)
                acc += S(lo | (((1ULL << (r + 1)) - 1) << b)) / (double)(1ULL << (r + 1));
        }
        printf("R %d %.10f\n", d, acc / M);
    }
    return 0;
}
