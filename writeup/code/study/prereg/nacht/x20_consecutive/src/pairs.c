#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
static u64 pair[840][840];
static u64 trip[120][120][120];
static const int QP[] = {3,4,5,7,8,10,12};
static const int NQP = 7;
static const int QT[] = {3,4,5,10};
static const int NQT = 4;

static void dump(FILE *f, u64 boundary, u64 pc, u64 np, u64 last) {
    fprintf(f, "B %llu primes %llu pairs %llu lastprime %llu\n", (unsigned long long)boundary, (unsigned long long)pc, (unsigned long long)np, (unsigned long long)last);
    for (int k = 0; k < NQP; k++) {
        int q = QP[k];
        static u64 t[16][16];
        memset(t, 0, sizeof t);
        for (int a = 0; a < 840; a++) for (int b = 0; b < 840; b++) if (pair[a][b]) t[a % q][b % q] += pair[a][b];
        fprintf(f, "P %d", q);
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) if (t[a][b]) fprintf(f, " %d,%d:%llu", a, b, (unsigned long long)t[a][b]);
        fprintf(f, "\n");
    }
    for (int k = 0; k < NQT; k++) {
        int q = QT[k];
        static u64 t[10][10][10];
        memset(t, 0, sizeof t);
        for (int a = 0; a < 120; a++) for (int b = 0; b < 120; b++) for (int c = 0; c < 120; c++) if (trip[a][b][c]) t[a % q][b % q][c % q] += trip[a][b][c];
        fprintf(f, "T %d", q);
        for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++) if (t[a][b][c]) fprintf(f, " %d,%d,%d:%llu", a, b, c, (unsigned long long)t[a][b][c]);
        fprintf(f, "\n");
    }
    fflush(f);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: pairs lo hi block\n"); return 1; }
    u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10), block = strtoull(argv[3], 0, 10);
    u64 sq = (u64)sqrtl((long double)hi) + 2;
    while (sq * sq < hi) sq++;
    u64 nb = sq / 2 + 1;
    uint8_t *bs = calloc(nb / 8 + 1, 1);
    for (u64 i = 1; i < nb; i++) {
        if (bs[i >> 3] & (1 << (i & 7))) continue;
        u64 p = 2 * i + 1;
        if (p * p > 2 * nb) continue;
        for (u64 j = (p * p) / 2; j < nb; j += p) bs[j >> 3] |= (1 << (j & 7));
    }
    u64 nbase = 0;
    for (u64 i = 1; i < nb; i++) if (!(bs[i >> 3] & (1 << (i & 7))) && 2 * i + 1 <= sq) nbase++;
    uint32_t *bp = malloc(nbase * sizeof(uint32_t));
    u64 *nx = malloc(nbase * sizeof(u64));
    nbase = 0;
    for (u64 i = 1; i < nb; i++) if (!(bs[i >> 3] & (1 << (i & 7))) && 2 * i + 1 <= sq) bp[nbase++] = (uint32_t)(2 * i + 1);
    free(bs);
    u64 s = lo & ~1ULL;
    for (u64 k = 0; k < nbase; k++) {
        u64 p = bp[k];
        u64 m = ((s + p - 1) / p) * p;
        if (m < p * p) m = p * p;
        if (!(m & 1)) m += p;
        nx[k] = (m - s - 1) / 2;
    }
    const u64 S = 1ULL << 24;
    uint8_t *seg = malloc(S + 8);
    u64 pc = 0, np = 0, last = 0, nextb = (block ? lo + block : hi);
    int r1 = -1, r2 = -1, t1 = -1, t2 = -1;
    if (lo <= 2 && hi > 2) { pc++; last = 2; }
    FILE *out = stdout;
    for (u64 base = s; base < hi; base += 2 * S) {
        memset(seg, 0, S);
        memset(seg + S, 1, 8);
        for (u64 k = 0; k < nbase; k++) {
            u64 j = nx[k], p = bp[k];
            for (; j < S; j += p) seg[j] = 1;
            nx[k] = j - S;
        }
        if (base == 0) seg[0] = 1;
        uint32_t bmod = (uint32_t)(base % 840), tmod = (uint32_t)(base % 120);
        for (u64 i = 0; i < S; i++) {
            if ((i & 7) == 0) {
                while (i < S && *(u64 *)(seg + i) == 0x0101010101010101ULL) i += 8;
                if (i >= S) break;
            }
            if (seg[i]) continue;
            u64 n = base + 2 * i + 1;
            if (n < lo) continue;
            if (n >= hi) break;
            while (block && n >= nextb) { dump(out, nextb, pc, np, last); nextb += block; }
            pc++;
            last = n;
            if (n <= 7) continue;
            int r = (int)((bmod + 2 * i + 1) % 840);
            int t = (int)((tmod + 2 * i + 1) % 120);
            if (r1 >= 0) { pair[r1][r]++; np++; }
            if (t2 >= 0) trip[t2][t1][t]++;
            r1 = r; t2 = t1; t1 = t;
            (void)r2;
        }
    }
    dump(out, hi, pc, np, last);
    return 0;
}
