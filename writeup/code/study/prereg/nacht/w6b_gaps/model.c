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

static uint8_t *sieve(int n, int dmax) {
    uint64_t size = 1ULL << n;
    uint8_t *a = calloc(size, 1);
    for (int d = 1; d <= dmax && d < n; d++)
        for (uint64_t k = 0; k < nirr[d]; k++) mark(a, n, irr[d][k], d);
    return a;
}

static int res3(uint64_t f) {
    int c[3] = {0, 0, 0};
    for (int i = 0; f; i++, f >>= 1) if (f & 1) c[i % 3] ^= 1;
    return (c[0] ^ c[2]) | ((c[1] ^ c[2]) << 1);
}

int main(int argc, char **argv) {
    int n = atoi(argv[1]), D = atoi(argv[2]);
    double count = atof(argv[3]);
    for (int d = 1; d <= D; d++) {
        uint8_t *a = sieve(d, d / 2);
        uint64_t size = 1ULL << d, c = 0;
        for (uint64_t i = 0; i < size; i++) if (!a[i]) c++;
        nirr[d] = c;
        irr[d] = malloc(c * 4 + 4);
        c = 0;
        for (uint64_t i = 0; i < size; i++) if (!a[i]) irr[d][c++] = (uint32_t)(i | size);
        free(a);
    }
    uint8_t *a = sieve(n, D);
    uint64_t size = 1ULL << n, base = size, nc = 0;
    for (uint64_t i = 0; i < size; i++) nc += !a[i];
    uint32_t *pos = malloc(nc * 4);
    nc = 0;
    for (uint64_t i = 0; i < size; i++) if (!a[i]) pos[nc++] = (uint32_t)i;
    double p = count / nc, lq = log1p(-p);
    printf("n %d D %d ncand %llu p %.8f\n", n, D, (unsigned long long)nc, p);
    int Hs[] = {16, 24, 32, 64, 100, 128, 256, 300, 512, 1000, 1024, 4096};
    double q = 1 - p;
    for (int hi = 0; hi < 12; hi++) {
        uint64_t H = Hs[hi];
        int64_t c = 0;
        for (uint64_t j = 0; j < H; j++) c += !a[j];
        double mu = count * H / size, m2 = 0, m3 = 0, m4 = 0;
        uint64_t nw = size - H + 1;
        for (uint64_t x = 0;; x++) {
            double dl = p * c - mu, v2 = p * q * c, v3 = v2 * (1 - 2 * p), v4 = v2 * (1 + 3 * (c - 2) * p * q);
            m2 += v2 + dl * dl;
            m3 += v3 + 3 * v2 * dl + dl * dl * dl;
            m4 += v4 + 4 * v3 * dl + 6 * v2 * dl * dl + dl * dl * dl * dl;
            if (x + H >= size) break;
            c += (int64_t)!a[x + H] - (int64_t)!a[x];
        }
        printf("wmodel %llu var %.6f m3 %.6f m4 %.6f\n", (unsigned long long)H, m2 / nw, m3 / nw, m4 / nw);
    }
    free(a);
    static double E[MAXG + 1];
    int lag = nc < 30000000;
    double *F = lag ? calloc(nc, sizeof(double)) : NULL, *Bk = lag ? calloc(nc, sizeof(double)) : NULL;
    double sg = 0, sg2 = 0, ngap = 0;
    static double t2[2][2], t4[4][4], t8[8][8], tq[4][4], dt[16][32];
    uint8_t *cl = malloc(nc);
    for (uint64_t i = 0; i < nc; i++) cl[i] = (uint8_t)(res3(base | pos[i]) | ((pos[i] >> 1) & 7) << 2);
    for (uint64_t i = 0; i < nc; i++) {
        double w = 1.0;
        for (uint64_t j = i + 1; j < nc; j++) {
            double pr = p * w;
            if (pr < 1e-17) break;
            uint64_t g = pos[j] - pos[i];
            double pp = p * pr;
            E[g < MAXG ? g : MAXG] += pp;
            if (lag) { F[i] += pr * g; Bk[j] += pr * g; }
            sg += pp * g; sg2 += pp * (double)g * g; ngap += pp;
            int c0 = cl[i], c1 = cl[j], b0 = c0 >> 2, b1 = c1 >> 2;
            t2[b0 & 1][b1 & 1] += pp;
            t4[b0 & 3][b1 & 3] += pp;
            t8[b0][b1] += pp;
            tq[c0 & 3][c1 & 3] += pp;
            { int gc = g / n > 15 ? 15 : (int)(g / n); dt[gc][63 - __builtin_clzll((uint64_t)(pos[i] ^ pos[j]))] += pp; }
            w *= 1 - p;
        }
    }
    double s11 = 0;
    if (lag) for (uint64_t i = 0; i < nc; i++) s11 += p * F[i] * Bk[i];
    double s12 = 0;
    if (lag)
        for (uint64_t i = 0; i < nc; i++) {
            double w = 1.0;
            for (uint64_t j = i + 1; j < nc; j++) {
                double pr = p * w;
                if (pr < 1e-17) break;
                s12 += p * pr * Bk[i] * F[j];
                w *= 1 - p;
            }
        }
    printf("ngap %.4f gapsum %.4f gap2sum %.4f lag1 %.4f lag2 %.4f\n", ngap, sg, sg2, s11, s12);
    printf("hist");
    for (int g = 0; g <= MAXG; g++) if (E[g] > 1e-12) printf(" %d:%.6g", g, E[g]);
    printf("\n");
    printf("t2"); for (int x = 0; x < 2; x++) for (int y = 0; y < 2; y++) printf(" %.4f", t2[x][y]); printf("\n");
    printf("t4"); for (int x = 0; x < 4; x++) for (int y = 0; y < 4; y++) printf(" %.4f", t4[x][y]); printf("\n");
    printf("t8"); for (int x = 0; x < 8; x++) for (int y = 0; y < 8; y++) printf(" %.4f", t8[x][y]); printf("\n");
    printf("tq"); for (int x = 1; x < 4; x++) for (int y = 1; y < 4; y++) printf(" %.4f", tq[x][y]); printf("\n");
    for (int c = 0; c < 16; c++) { printf("depth %d", c); for (int e = 0; e < 32; e++) printf(" %.6g", dt[c][e]); printf("\n"); }
    (void)lq;
    return 0;
}
