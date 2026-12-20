#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MW 40
typedef uint64_t u64;

static u64 spread[256];

static void init_spread(void) {
    for (int b = 0; b < 256; b++) {
        u64 s = 0;
        for (int i = 0; i < 8; i++) if (b >> i & 1) s |= 1ULL << (2 * i);
        spread[b] = s;
    }
}

static int pdeg(const u64 *a, int w) {
    for (int i = w - 1; i >= 0; i--) if (a[i]) return i * 64 + 63 - __builtin_clzll(a[i]);
    return -1;
}

static void xor_shift(u64 *dst, const u64 *src, int sw, int sh) {
    int ws = sh >> 6, bs = sh & 63;
    if (bs == 0) {
        for (int i = 0; i < sw; i++) dst[i + ws] ^= src[i];
        return;
    }
    for (int i = 0; i < sw; i++) {
        dst[i + ws] ^= src[i] << bs;
        dst[i + ws + 1] ^= src[i] >> (64 - bs);
    }
}

static void reduce(u64 *r, int rw, const u64 *f, int n) {
    int fw = n / 64 + 1;
    for (int j = pdeg(r, rw); j >= n; j--) {
        if (r[j >> 6] >> (j & 63) & 1) xor_shift(r, f, fw, j - n);
    }
}

static void sqmod(u64 *x, const u64 *f, int n) {
    int w = n / 64 + 1;
    u64 r[2 * MW + 2];
    memset(r, 0, sizeof(r));
    for (int i = 0; i < w; i++) {
        u64 v = x[i];
        u64 lo = 0, hi = 0;
        for (int b = 0; b < 4; b++) lo |= spread[(v >> (8 * b)) & 255] << (16 * b);
        for (int b = 0; b < 4; b++) hi |= spread[(v >> (32 + 8 * b)) & 255] << (16 * b);
        r[2 * i] = lo;
        r[2 * i + 1] = hi;
    }
    reduce(r, 2 * w + 2, f, n);
    memcpy(x, r, w * sizeof(u64));
}

static int pgcd(u64 *a, u64 *b, int w, u64 *out) {
    u64 A[MW], B[MW];
    memcpy(A, a, w * 8);
    memcpy(B, b, w * 8);
    u64 *p = A, *q = B;
    int dq = pdeg(q, w);
    while (dq >= 0) {
        int dp = pdeg(p, w);
        while (dp >= dq) {
            int sh = dp - dq;
            int qw = dq / 64 + 1;
            u64 tmp[MW + 2];
            memset(tmp, 0, sizeof(tmp));
            xor_shift(tmp, q, qw, sh);
            for (int i = 0; i < w; i++) p[i] ^= tmp[i];
            dp = pdeg(p, w);
        }
        u64 *t = p; p = q; q = t;
        dq = pdeg(q, w);
    }
    memcpy(out, p, w * 8);
    return pdeg(p, w);
}

static void pdiv(u64 *f, const u64 *g, int w) {
    u64 Q[MW];
    memset(Q, 0, sizeof(Q));
    int dg = pdeg(g, w);
    int gw = dg / 64 + 1;
    int df = pdeg(f, w);
    while (df >= dg) {
        int sh = df - dg;
        Q[sh >> 6] |= 1ULL << (sh & 63);
        u64 tmp[MW + 2];
        memset(tmp, 0, sizeof(tmp));
        xor_shift(tmp, g, gw, sh);
        for (int i = 0; i < w; i++) f[i] ^= tmp[i];
        df = pdeg(f, w);
    }
    memcpy(f, Q, w * 8);
}

static int squarefree(const u64 *f, int n) {
    int w = n / 64 + 1;
    u64 d[MW], F[MW], g[MW];
    memset(d, 0, sizeof(d));
    for (int j = 1; j <= n; j += 2) if (f[j >> 6] >> (j & 63) & 1) d[(j - 1) >> 6] |= 1ULL << ((j - 1) & 63);
    if (pdeg(d, w) < 0) return 0;
    memcpy(F, f, w * 8);
    return pgcd(F, d, w, g) == 0;
}

static int ddf(const u64 *f0, int n, int *cnt) {
    int w = n / 64 + 1;
    u64 f[MW], x[MW], h[MW], g[MW];
    memset(f, 0, sizeof(f));
    memcpy(f, f0, w * 8);
    memset(x, 0, sizeof(x));
    x[0] = 2;
    for (int i = 0; i <= n; i++) cnt[i] = 0;
    int m = n, r = 0;
    for (int i = 1; 2 * i <= m; i++) {
        sqmod(x, f, m);
        memcpy(h, x, w * 8);
        h[0] ^= 2;
        int dg = pgcd(f, h, w, g);
        if (dg > 0) {
            cnt[i] += dg / i;
            r += dg / i;
            pdiv(f, g, w);
            m = pdeg(f, w);
            reduce(x, w, f, m);
        }
    }
    if (m > 0) { cnt[m]++; r++; }
    return r;
}

static void setpoly(u64 *f, int *e, int ne) {
    memset(f, 0, MW * 8);
    for (int i = 0; i < ne; i++) f[e[i] >> 6] ^= 1ULL << (e[i] & 63);
}

static int naive_pattern(const u64 *f0, int n, int *cnt) {
    u64 f[MW];
    memcpy(f, f0, MW * 8);
    for (int i = 0; i <= n; i++) cnt[i] = 0;
    int r = 0;
    for (u64 g = 2; ; g++) {
        int dg = 63 - __builtin_clzll(g);
        int df = pdeg(f, MW);
        if (2 * dg > df) break;
        for (;;) {
            u64 G[MW], R[MW];
            memset(G, 0, sizeof(G));
            G[0] = g;
            memcpy(R, f, sizeof(R));
            reduce(R, MW, G, dg);
            if (pdeg(R, MW) >= 0) break;
            pdiv(f, G, MW);
            cnt[dg]++; r++;
        }
    }
    int df = pdeg(f, MW);
    if (df > 0) { cnt[df]++; r++; }
    return r;
}

static void print_pattern(int *cnt, int n) {
    int first = 1;
    for (int d = 1; d <= n; d++) for (int j = 0; j < cnt[d]; j++) { printf(first ? "%d" : ".%d", d); first = 0; }
}

int main(int argc, char **argv) {
    init_spread();
    if (argc < 2) return 1;
    int cnt[2100], cnt2[2100];
    u64 f[MW];
    if (!strcmp(argv[1], "validate")) {
        int bad = 0, tot = 0;
        for (int n = 2; n <= 20; n++) {
            for (u64 c = 1; c < (1ULL << n); c += 2) {
                memset(f, 0, sizeof(f));
                f[0] = c | (1ULL << n);
                if (!squarefree(f, n)) continue;
                int r1 = ddf(f, n, cnt);
                int r2 = naive_pattern(f, n, cnt2);
                tot++;
                if (r1 != r2 || memcmp(cnt, cnt2, (n + 1) * sizeof(int))) bad++;
            }
        }
        printf("validated %d squarefree polys, mismatches %d\n", tot, bad);
        return 0;
    }
    if (!strcmp(argv[1], "irrcount")) {
        for (int n = 1; n <= 20; n++) {
            int c = 0;
            for (u64 v = 0; v < (1ULL << n); v++) {
                memset(f, 0, sizeof(f));
                f[0] = v | (1ULL << n);
                if (n == 1) { c++; continue; }
                if (!(v & 1)) continue;
                if (!squarefree(f, n)) continue;
                if (ddf(f, n, cnt) == 1) c++;
            }
            printf("%d %d\n", n, c);
        }
        return 0;
    }
    if (!strcmp(argv[1], "tri")) {
        int n1 = atoi(argv[2]), n2 = atoi(argv[3]);
        for (int n = n1; n <= n2; n++) for (int k = 1; k < n; k++) {
            int e[3] = {n, k, 0};
            setpoly(f, e, 3);
            printf("%d %d ", n, k);
            if (!squarefree(f, n)) { printf("-1 S\n"); continue; }
            int r = ddf(f, n, cnt);
            printf("%d ", r);
            print_pattern(cnt, n);
            printf("\n");
        }
        return 0;
    }
    if (!strcmp(argv[1], "pent")) {
        int n1 = atoi(argv[2]), n2 = atoi(argv[3]);
        for (int n = n1; n <= n2; n++) for (int a = 3; a < n; a++) for (int b = 2; b < a; b++) for (int c = 1; c < b; c++) {
            int e[5] = {n, a, b, c, 0};
            setpoly(f, e, 5);
            int r = squarefree(f, n) ? ddf(f, n, cnt) : -1;
            int c1 = r > 0 ? cnt[1] : 0;
            int c2 = r > 0 ? cnt[2] : 0;
            printf("%d %d %d %d %d %d %d\n", n, a, b, c, r, c1, c2);
        }
        return 0;
    }
    if (!strcmp(argv[1], "stdin")) {
        char line[20000];
        while (fgets(line, sizeof(line), stdin)) {
            int e[600], ne = 0;
            char *p = line, *q;
            for (;;) {
                long v = strtol(p, &q, 10);
                if (q == p) break;
                e[ne++] = (int)v; p = q;
            }
            if (ne < 2) continue;
            int n = e[0];
            setpoly(f, e, ne);
            int r = squarefree(f, n) ? ddf(f, n, cnt) : -1;
            printf("%d\n", r);
        }
        return 0;
    }
    if (!strcmp(argv[1], "pentsample")) {
        int n1 = atoi(argv[2]), n2 = atoi(argv[3]), step = atoi(argv[4]), count = atoi(argv[5]);
        u64 st = strtoull(argv[6], 0, 10) * 2654435761ULL + 12345;
        for (int n = n1; n <= n2; n += step) for (int i = 0; i < count; i++) {
            int a, b, c;
            do {
                st ^= st << 13; st ^= st >> 7; st ^= st << 17; a = 1 + st % (n - 1);
                st ^= st << 13; st ^= st >> 7; st ^= st << 17; b = 1 + st % (n - 1);
                st ^= st << 13; st ^= st >> 7; st ^= st << 17; c = 1 + st % (n - 1);
            } while (!(a > b && b > c));
            int e[5] = {n, a, b, c, 0};
            setpoly(f, e, 5);
            int r = squarefree(f, n) ? ddf(f, n, cnt) : -1;
            int c1 = r > 0 ? cnt[1] : 0;
            int c2 = r > 0 ? cnt[2] : 0;
            printf("%d %d %d %d %d %d %d\n", n, a, b, c, r, c1, c2);
        }
        return 0;
    }
    return 1;
}
