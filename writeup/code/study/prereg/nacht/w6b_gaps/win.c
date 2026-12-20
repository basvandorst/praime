#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

#define MAXG 8192
static uint32_t *irr[16];
static uint64_t nirr[16];

static void mark(uint8_t *a, int n, uint64_t p, int d) {
    int e = n - d;
    uint64_t m = p << e, top = 1ULL << n, cnt = 1ULL << e;
    for (uint64_t g = 0;;) {
        a[m ^ top] = 1;
        g++;
        if (g == cnt) break;
        m ^= p << __builtin_ctzll(g);
    }
}

static uint8_t *sieve(int n) {
    uint64_t size = 1ULL << n;
    uint8_t *a = calloc(size, 1);
    for (int d = 1; 2 * d <= n; d++)
        for (uint64_t k = 0; k < nirr[d]; k++) mark(a, n, irr[d][k], d);
    return a;
}

static int res3(uint64_t f) {
    int c[3] = {0, 0, 0};
    for (int i = 0; f; i++, f >>= 1) if (f & 1) c[i % 3] ^= 1;
    return (c[0] ^ c[2]) | ((c[1] ^ c[2]) << 1);
}

int main(int argc, char **argv) {
    int n = atoi(argv[1]);
    for (int d = 1; d <= 14 && 2 * d <= n; d++) {
        uint8_t *a = sieve(d);
        uint64_t size = 1ULL << d, c = 0;
        for (uint64_t i = 0; i < size; i++) if (!a[i]) c++;
        nirr[d] = c;
        irr[d] = malloc(c * 4 + 4);
        c = 0;
        for (uint64_t i = 0; i < size; i++) if (!a[i]) irr[d][c++] = (uint32_t)(i | size);
        free(a);
    }
    uint8_t *a = sieve(n);
    uint64_t size = 1ULL << n;
    for (uint64_t i = 0; i < size; i++) a[i] = !a[i];
    uint64_t cnt = 0;
    for (uint64_t i = 0; i < size; i++) cnt += a[i];
    printf("n %d count %llu\n", n, (unsigned long long)cnt);
    int ks[] = {8, 10, 12};
    for (int ki = 0; ki < 3; ki++) {
        int k = ks[ki];
        uint64_t K = 1ULL << k, nb = size >> k;
        uint32_t *bc = calloc(nb, 4);
        for (uint64_t i = 0; i < size; i++) bc[i >> k] += a[i];
        uint64_t ss[] = {K / 2, K / 4, 3 * K / 4};
        for (int si = 0; si < 3; si++) {
            uint64_t s0 = ss[si];
            double c1[40] = {0}, c2[40] = {0}, cn[40] = {0};
            for (uint64_t m = 0; m + 1 < nb; m++) {
                uint64_t c = 0;
                for (uint64_t j = m * K + s0; j < (m + 1) * K + s0; j++) c += a[j];
                int r = __builtin_ctzll(~m);
                c1[r] += c; c2[r] += (double)c * c; cn[r] += 1;
            }
            for (int r = 0; r < 40; r++) if (cn[r] > 0)
                printf("W %d %llu %d %.0f %.0f %.0f\n", k, (unsigned long long)s0, r, cn[r], c1[r], c2[r]);
        }
        free(bc);
    }
    free(a);
    return 0;
}
