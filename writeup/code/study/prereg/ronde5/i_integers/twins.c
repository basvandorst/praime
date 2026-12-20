#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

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

static inline uint64_t shifted(const uint64_t *w, int64_t i, int q, int r) {
    if (!r) return w[i + q];
    return (w[i + q] >> r) | (w[i + q + 1] << (64 - r));
}

static uint64_t count_words(const uint64_t *w, int64_t a, int64_t b, int q, int r) {
    uint64_t c = 0;
    if (!r) {
        for (int64_t i = a; i < b; i++) c += __builtin_popcountll(w[i] & w[i + q]);
    } else {
        int rr = 64 - r;
        for (int64_t i = a; i < b; i++) c += __builtin_popcountll(w[i] & ((w[i + q] >> r) | (w[i + q + 1] << rr)));
    }
    return c;
}

static int run_short(int nx, int64_t *xs, int64_t H, const char *out) {
    int64_t S = H / 2;
    int nh = (int)(H / 2);
    int64_t imax_last = (xs[nx - 1] - 1) / 2;
    make_primes((int64_t)sqrt((double)(2 * (imax_last + S + 200) + 1)) + 10);
    int64_t SEGW = 1 << 15;
    int64_t extra = S / 64 + 3;
    uint64_t *w = malloc((SEGW + extra) * 8);
    uint64_t *acc = calloc(nh + 1, 8);
    uint64_t primes = 0;
    int j = 0;
    int64_t W0 = 0;
    while (j < nx) {
        int64_t im = (xs[j] - 1) / 2;
        int64_t wl = (im + 1) / 64, rem = (im + 1) % 64;
        int64_t W1 = W0 + SEGW;
        if (W1 > wl) W1 = wl;
        int64_t nw = (W1 - W0) + extra;
        if (W1 == W0) nw = 1 + extra;
        sieve_window(w, W0 * 64, nw);
        if (W1 > W0) {
            for (int64_t i = 0; i < W1 - W0; i++) primes += __builtin_popcountll(w[i]);
            for (int t = 1; t <= nh; t++) acc[t] += count_words(w, 0, W1 - W0, (int)(t >> 6), (int)(t & 63));
            W0 = W1;
            continue;
        }
        uint64_t mask = rem ? ((1ULL << rem) - 1) : 0;
        char fn[512];
        snprintf(fn, sizeof fn, "%s_%lld.txt", out, (long long)xs[j]);
        FILE *f = fopen(fn, "w");
        uint64_t pp = primes + __builtin_popcountll(w[0] & mask);
        fprintf(f, "# x %lld H %lld pi_odd %llu\n", (long long)xs[j], (long long)H, (unsigned long long)pp);
        for (int t = 1; t <= nh; t++) {
            uint64_t c = acc[t] + __builtin_popcountll(w[0] & mask & shifted(w, 0, (int)(t >> 6), (int)(t & 63)));
            fprintf(f, "%d %llu\n", 2 * t, (unsigned long long)c);
        }
        fclose(f);
        fprintf(stderr, "x=%lld done pi_odd=%llu\n", (long long)xs[j], (unsigned long long)pp);
        j++;
    }
    return 0;
}

static int run_full(int64_t x, const char *out) {
    int64_t imax = (x - 1) / 2;
    int64_t top = 2 * x;
    int64_t nbits = (top - 1) / 2 + 1;
    int64_t nw = nbits / 64 + 4;
    make_primes((int64_t)sqrt((double)(2 * nw * 64 + 1)) + 10);
    uint64_t *w = malloc(nw * 8);
    sieve_window(w, 0, nw);
    int64_t lastbit = (top - 1) / 2;
    for (int64_t i = lastbit + 1; i < nw * 64; i++) w[i >> 6] &= ~(1ULL << (i & 63));
    uint64_t pix = 0;
    for (int64_t i = 0; i <= imax; i++) pix += (w[i >> 6] >> (i & 63)) & 1;
    char fn[512];
    snprintf(fn, sizeof fn, "%s_%lld.txt", out, (long long)x);
    FILE *f = fopen(fn, "w");
    fprintf(f, "# x %lld full pi_odd %llu ; columns: h A_prereg A_box\n", (long long)x, (unsigned long long)pix);
    for (int64_t h = 2; h <= x; h += 2) {
        int64_t s = h / 2;
        int q = (int)(s >> 6), r = (int)(s & 63);
        int64_t ib = (x - h - 1) / 2;
        uint64_t cb = 0, cp = 0;
        if (x - h >= 1) {
            int64_t wb = (ib + 1) / 64, rb = (ib + 1) % 64;
            cb = count_words(w, 0, wb, q, r);
            if (rb) cb += __builtin_popcountll(w[wb] & shifted(w, wb, q, r) & ((1ULL << rb) - 1));
        }
        int64_t wp = (imax + 1) / 64, rp = (imax + 1) % 64;
        cp = count_words(w, 0, wp, q, r);
        if (rp) cp += __builtin_popcountll(w[wp] & shifted(w, wp, q, r) & ((1ULL << rp) - 1));
        fprintf(f, "%lld %llu %llu\n", (long long)h, (unsigned long long)cp, (unsigned long long)cb);
    }
    fclose(f);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: twins short H out x1 x2 ... | twins full x out\n"); return 1; }
    if (!strcmp(argv[1], "short")) {
        int64_t H = atoll(argv[2]);
        int nx = argc - 4;
        int64_t xs[32];
        for (int i = 0; i < nx; i++) xs[i] = (int64_t)atof(argv[4 + i]);
        return run_short(nx, xs, H, argv[3]);
    }
    return run_full((int64_t)atof(argv[2]), argv[3]);
}
