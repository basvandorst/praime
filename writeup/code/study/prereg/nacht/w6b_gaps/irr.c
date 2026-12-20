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
    uint64_t size = 1ULL << n, base = size;
    for (uint64_t i = 0; i < size; i++) a[i] = !a[i];
    uint64_t cnt = 0;
    for (uint64_t i = 0; i < size; i++) cnt += a[i];
    printf("n %d count %llu\n", n, (unsigned long long)cnt);

    static uint64_t gh[MAXG + 1];
    double s1 = 0, s2 = 0, s11 = 0, s12 = 0;
    uint64_t maxg = 0, maxpos = 0, ng = 0;
    static uint64_t t2[2][2], t4[4][4], t8[8][8], tq[4][4], tsame[3];
    static uint64_t dt[16][32];
    uint64_t prev = 0, g1 = 0, g2 = 0;
    for (uint64_t i = 0; i < size; i++) {
        if (!a[i]) continue;
        uint64_t f = base | i;
        if (prev) {
            uint64_t g = f - prev;
            gh[g < MAXG ? g : MAXG]++;
            if (g > maxg) { maxg = g; maxpos = prev; }
            s1 += g; s2 += (double)g * g;
            if (g1) s11 += (double)g * g1;
            if (g2) s12 += (double)g * g2;
            ng++;
            g2 = g1; g1 = g;
            { int gc = g / n > 15 ? 15 : (int)(g / n); dt[gc][63 - __builtin_clzll(f ^ prev)]++; }
            t2[(prev >> 1) & 1][(f >> 1) & 1]++;
            t4[(prev >> 1) & 3][(f >> 1) & 3]++;
            t8[(prev >> 1) & 7][(f >> 1) & 7]++;
            tq[res3(prev)][res3(f)]++;
        }
        prev = f;
    }
    printf("gaps %llu maxgap %llu at %llu\n", (unsigned long long)ng, (unsigned long long)maxg, (unsigned long long)maxpos);
    printf("gapsum %.0f gap2sum %.0f lag1 %.0f lag2 %.0f\n", s1, s2, s11, s12);
    printf("hist");
    for (int g = 0; g <= MAXG; g++) if (gh[g]) printf(" %d:%llu", g, (unsigned long long)gh[g]);
    printf("\n");
    printf("t2"); for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) printf(" %llu", (unsigned long long)t2[x][y]); printf("\n");
    printf("t4"); for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) printf(" %llu", (unsigned long long)t4[x][y]); printf("\n");
    printf("t8"); for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) printf(" %llu", (unsigned long long)t8[x][y]); printf("\n");
    printf("tq"); for (int x = 1; x < 4; x++) for (int y = 1; y < 4; y++) printf(" %llu", (unsigned long long)tq[x][y]); printf("\n");
    for (int c = 0; c < 16; c++) { printf("depth %d", c); for (int e = 0; e < 32; e++) printf(" %llu", (unsigned long long)dt[c][e]); printf("\n"); }

    for (int k = 1; k <= n - 6; k++) {
        uint64_t H = 1ULL << k, nb = size >> k;
        double m1 = 0, m2 = 0;
        for (uint64_t b = 0; b < nb; b++) {
            uint64_t c = 0;
            for (uint64_t j = 0; j < H; j++) c += a[(b << k) + j];
            m1 += c; m2 += (double)c * c;
        }
        m1 /= nb; m2 = m2 / nb - m1 * m1;
        printf("aligned %d %llu mean %.6f var %.6f\n", k, (unsigned long long)nb, m1, m2);
    }
    int Hs[] = {16, 24, 32, 64, 100, 128, 256, 300, 512, 1000, 1024, 4096};
    for (int hi = 0; hi < 12; hi++) {
        uint64_t H = Hs[hi];
        int64_t c = 0;
        for (uint64_t j = 0; j < H; j++) c += a[j];
        double m1 = 0, m2 = 0, m3 = 0, m4 = 0;
        uint64_t nw = size - H + 1;
        double mu = (double)cnt * H / size;
        for (uint64_t x = 0;; x++) {
            double d = c - mu;
            m1 += d; m2 += d * d; m3 += d * d * d; m4 += d * d * d * d;
            if (x + H >= size) break;
            c += a[x + H] - a[x];
        }
        m1 /= nw; m2 /= nw; m3 /= nw; m4 /= nw;
        double var = m2 - m1 * m1;
        printf("sliding %llu nw %llu mean %.6f var %.6f m3 %.6f m4 %.6f\n", (unsigned long long)H, (unsigned long long)nw, mu + m1, var, m3, m4);
    }
    free(a);
    return 0;
}
