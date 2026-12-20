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

static void mark_multiples(uint8_t *a, int n, uint64_t p, int d, uint8_t add, uint8_t orbits) {
    int e = n - d;
    uint64_t m = p << e;
    uint64_t top = 1ULL << n;
    uint64_t cnt = 1ULL << e;
    for (uint64_t g = 0;;) {
        uint64_t idx = m ^ top;
        a[idx] = (uint8_t)((a[idx] + add) | orbits);
        g++;
        if (g == cnt) break;
        m ^= p << __builtin_ctzll(g);
    }
}

int main(int argc, char **argv) {
    int nmax = atoi(argv[1]);
    int dumpirr = atoi(argv[2]);
    int dumpmu = atoi(argv[3]);
    for (int n = 1; n <= nmax; n++) {
        uint64_t size = 1ULL << n;
        uint8_t *a = calloc(size, 1);
        for (int d = 1; d < n; d++)
            for (uint64_t k = 0; k < nirr[d]; k++)
                mark_multiples(a, n, irr[d][k], d, 1, 0);
        for (int d = 1; 2 * d <= n; d++)
            for (uint64_t k = 0; k < nirr[d]; k++) {
                uint64_t p = irr[d][k];
                mark_multiples(a, n, clmul(p, p), 2 * d, 0, 0x80);
            }
        uint64_t c = 0;
        for (uint64_t i = 0; i < size; i++) if (a[i] == 0) c++;
        nirr[n] = c;
        irr[n] = malloc(c * sizeof(uint32_t) + 4);
        c = 0;
        for (uint64_t i = 0; i < size; i++) if (a[i] == 0) irr[n][c++] = (uint32_t)(i | size);
        printf("%d %llu\n", n, (unsigned long long)nirr[n]);
        fflush(stdout);
        char fn[64];
        if (n <= dumpirr) {
            snprintf(fn, sizeof fn, "data/irr%02d.bin", n);
            FILE *f = fopen(fn, "wb"); fwrite(irr[n], 4, nirr[n], f); fclose(f);
        }
        if (n <= dumpmu) {
            int8_t *mu = (int8_t *)a;
            for (uint64_t i = 0; i < size; i++) {
                uint8_t v = a[i];
                mu[i] = (v & 0x80) ? 0 : (v == 0 ? -1 : ((v & 1) ? -1 : 1));
            }
            snprintf(fn, sizeof fn, "data/mu%02d.bin", n);
            FILE *f = fopen(fn, "wb"); fwrite(mu, 1, size, f); fclose(f);
        }
        free(a);
    }
    return 0;
}
