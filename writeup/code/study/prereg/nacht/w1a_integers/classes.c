#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define NG 16
#define DMAX 60
static const int GM[NG] = {4320, 5880, 50, 660, 156, 102, 114, 46, 58, 31, 37, 41, 43, 47, 53, 59};
static int goff[NG + 1];
static uint64_t *cnt;
static double *part;
static long double *tot;
static int dgroup[DMAX + 1];

static int *pr;
static int npr;

static void make_primes(int64_t lim) {
    char *s = calloc(lim + 1, 1);
    pr = malloc(sizeof(int) * (lim / 2 + 100));
    npr = 0;
    for (int64_t i = 3; i <= lim; i += 2) {
        if (s[i]) continue;
        pr[npr++] = (int)i;
        for (int64_t j = i * i; j <= lim; j += 2 * i) s[j] = 1;
    }
    free(s);
}

static void sieve_window(uint64_t *w, int64_t i0, int64_t nw) {
    int64_t i1 = i0 + nw * 64;
    memset(w, 0xff, nw * 8);
    if (i0 == 0) w[0] &= ~1ULL;
    int64_t nmax = 2 * i1 - 1;
    for (int t = 0; t < npr; t++) {
        int64_t p = pr[t];
        if (p * p > nmax) break;
        int64_t n0 = 2 * i0 + 1;
        int64_t m = p * p;
        if (m < n0) {
            m = ((n0 + p - 1) / p) * p;
            if (!(m & 1)) m += p;
        }
        for (int64_t i = (m - 1) / 2 - i0; i < nw * 64; i += p) w[i >> 6] &= ~(1ULL << (i & 63));
    }
}

static inline void add_prime(uint64_t n) {
    double lg = log((double)n);
    uint32_t r;
#define ADD(g, M) r = goff[g] + (uint32_t)(n % M); cnt[r]++; part[r] += lg;
    ADD(0, 4320) ADD(1, 5880) ADD(2, 50) ADD(3, 660) ADD(4, 156) ADD(5, 102) ADD(6, 114) ADD(7, 46)
    ADD(8, 58) ADD(9, 31) ADD(10, 37) ADD(11, 41) ADD(12, 43) ADD(13, 47) ADD(14, 53) ADD(15, 59)
}

static void flush(void) {
    for (int i = 0; i < goff[NG]; i++) { tot[i] += part[i]; part[i] = 0; }
}

static void dump(FILE *f, int64_t x, uint64_t pi) {
    flush();
    fprintf(f, "X %lld %llu\n", (long long)x, (unsigned long long)pi);
    for (int d = 1; d <= DMAX; d++) {
        int g = dgroup[d], M = GM[g];
        fprintf(f, "D %d", d);
        for (int r = 0; r < d; r++) {
            uint64_t c = 0;
            for (int s = r; s < M; s += d) c += cnt[goff[g] + s];
            fprintf(f, " %llu", (unsigned long long)c);
        }
        fprintf(f, "\nT %d", d);
        for (int r = 0; r < d; r++) {
            long double t = 0;
            for (int s = r; s < M; s += d) t += tot[goff[g] + s];
            fprintf(f, " %.6Lf", t);
        }
        fprintf(f, "\n");
    }
    fflush(f);
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: classes kmax out\n"); return 1; }
    int kmax = atoi(argv[1]);
    FILE *f = fopen(argv[2], "w");
    int64_t *xs = malloc(sizeof(int64_t) * (kmax + 1));
    for (int k = 0; k <= kmax; k++) xs[k] = llround(pow(10.0, 6.0 + k / 100.0));
    goff[0] = 0;
    for (int g = 0; g < NG; g++) goff[g + 1] = goff[g] + GM[g];
    for (int d = 1; d <= DMAX; d++) {
        dgroup[d] = -1;
        for (int g = 0; g < NG; g++) if (GM[g] % d == 0) { dgroup[d] = g; break; }
        if (dgroup[d] < 0) { fprintf(stderr, "no group for %d\n", d); return 1; }
    }
    cnt = calloc(goff[NG], 8);
    part = calloc(goff[NG], 8);
    tot = calloc(goff[NG], sizeof(long double));
    int64_t xmax = xs[kmax];
    make_primes((int64_t)sqrt((double)xmax) + 100);
    int64_t SEGW = 1 << 16;
    uint64_t *w = malloc(SEGW * 8);
    uint64_t pi = 0;
    int k = 0;
    add_prime(2); pi = 1;
    uint64_t since = 0;
    for (int64_t W0 = 0; k <= kmax; W0 += SEGW) {
        sieve_window(w, W0 * 64, SEGW);
        for (int64_t j = 0; j < SEGW && k <= kmax; j++) {
            uint64_t b = w[j];
            while (b) {
                int t = __builtin_ctzll(b);
                b &= b - 1;
                uint64_t n = 2 * (uint64_t)((W0 + j) * 64 + t) + 1;
                while (k <= kmax && (int64_t)n > xs[k]) { dump(f, xs[k], pi); fprintf(stderr, "k=%d x=%lld pi=%llu\n", k, (long long)xs[k], (unsigned long long)pi); k++; }
                if (k > kmax) break;
                add_prime(n);
                pi++;
                if (++since == 65536) { flush(); since = 0; }
            }
        }
    }
    fclose(f);
    return 0;
}
