#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

static int q, p, r, d, R, M, N, Qcount;
static int64_t pM;
static int addt[32][32], mult[32][32], negt[32], invt[32];
static int modpoly[4];

static void build_field(void)
{
    if (q == 4) { modpoly[0] = 1; modpoly[1] = 1; }
    if (q == 8) { modpoly[0] = 1; modpoly[1] = 1; modpoly[2] = 0; }
    if (q == 9) { modpoly[0] = 1; modpoly[1] = 0; }
    if (q == 16) { modpoly[0] = 1; modpoly[1] = 1; modpoly[2] = 0; modpoly[3] = 0; }
    if (q == 25) { modpoly[0] = 2; modpoly[1] = 1; }
    if (q == 27) { modpoly[0] = 1; modpoly[1] = 2; modpoly[2] = 0; }
    for (int a = 0; a < q; a++)
        for (int b = 0; b < q; b++) {
            int A[4], B[4], C[8] = {0}, S = 0, x = a, y = b;
            for (int i = 0; i < r; i++) { A[i] = x % p; x /= p; B[i] = y % p; y /= p; }
            int sum = 0, pw = 1;
            for (int i = 0; i < r; i++) { sum += ((A[i] + B[i]) % p) * pw; pw *= p; }
            addt[a][b] = sum;
            for (int i = 0; i < r; i++)
                for (int k = 0; k < r; k++) C[i + k] = (C[i + k] + A[i] * B[k]) % p;
            for (int i = 2 * r - 2; i >= r; i--) {
                int c = C[i];
                C[i] = 0;
                for (int k = 0; k < r; k++) C[i - r + k] = ((C[i - r + k] - c * modpoly[k]) % p + p) % p;
            }
            pw = 1;
            for (int i = 0; i < r; i++) { S += C[i] * pw; pw *= p; }
            mult[a][b] = S;
        }
    for (int a = 0; a < q; a++)
        for (int b = 0; b < q; b++) {
            if (addt[a][b] == 0) negt[a] = b;
            if (mult[a][b] == 1) invt[a] = b;
        }
}

static int pdeg(const int *a, int n)
{
    for (int i = n - 1; i >= 0; i--)
        if (a[i]) return i;
    return -1;
}

static void pmodp(int *a, int na, const int *m, int dm)
{
    int lc = invt[m[dm]];
    for (int i = na - 1; i >= dm; i--) {
        if (!a[i]) continue;
        int c = mult[a[i]][lc];
        for (int k = 0; k <= dm; k++)
            a[i - dm + k] = addt[a[i - dm + k]][negt[mult[c][m[k]]]];
    }
}

static int gcd_is_one(const int *a0, const int *b0, int n)
{
    int a[64], b[64];
    memcpy(a, a0, sizeof(int) * n);
    memcpy(b, b0, sizeof(int) * n);
    for (;;) {
        int db = pdeg(b, n);
        if (db < 0) return pdeg(a, n) == 0;
        pmodp(a, n, b, db);
        int t[64];
        memcpy(t, a, sizeof(int) * n);
        memcpy(a, b, sizeof(int) * n);
        memcpy(b, t, sizeof(int) * n);
    }
}

static int P[16];

static void fmul(const int *a, const int *b, int *out)
{
    int t[32] = {0};
    for (int i = 0; i < d; i++)
        if (a[i])
            for (int k = 0; k < d; k++)
                t[i + k] = addt[t[i + k]][mult[a[i]][b[k]]];
    pmodp(t, 2 * d - 1, P, d);
    memcpy(out, t, sizeof(int) * d);
}

static int irreducible(void)
{
    int x[16] = {0};
    x[1] = 1;
    for (int i = 1; i <= d / 2; i++) {
        int y[16];
        memcpy(y, x, sizeof(y));
        for (int k = 1; k < q; k++) fmul(y, x, y);
        memcpy(x, y, sizeof(x));
        int g[64] = {0};
        for (int k = 0; k < d; k++) g[k] = x[k];
        g[1] = addt[g[1]][negt[1]];
        int pp[64] = {0};
        for (int k = 0; k <= d; k++) pp[k] = P[k];
        if (!gcd_is_one(pp, g, d + 1)) return 0;
    }
    return 1;
}

static int encode(const int *a)
{
    int c = 0;
    for (int i = d - 1; i >= 0; i--) c = c * q + a[i];
    return c;
}

static int64_t mulmodp(int64_t a, int64_t b) { return (a * b) % pM; }

static int64_t H[32];

static void grmul(const int64_t *a, const int64_t *b, int64_t *out)
{
    int64_t t[64] = {0};
    for (int i = 0; i < R; i++)
        if (a[i])
            for (int k = 0; k < R; k++)
                t[i + k] = (t[i + k] + mulmodp(a[i], b[k])) % pM;
    for (int i = 2 * R - 2; i >= R; i--) {
        int64_t c = t[i];
        if (!c) continue;
        t[i] = 0;
        for (int k = 0; k < R; k++)
            t[i - R + k] = ((t[i - R + k] - mulmodp(c, H[k])) % pM + pM) % pM;
    }
    memcpy(out, t, sizeof(int64_t) * R);
}

static void grpow(const int64_t *a, int64_t e, int64_t *out)
{
    int64_t res[32] = {0}, b[32];
    res[0] = 1;
    memcpy(b, a, sizeof(int64_t) * R);
    while (e) {
        if (e & 1) grmul(res, b, res);
        grmul(b, b, b);
        e >>= 1;
    }
    memcpy(out, res, sizeof(int64_t) * R);
}

static void to_fp(const int *a, int *v)
{
    for (int i = 0; i < d; i++) {
        int x = a[i];
        for (int k = 0; k < r; k++) { v[r * i + k] = x % p; x /= p; }
    }
}

static int modinv_p(int a)
{
    for (int b = 1; b < p; b++)
        if (a * b % p == 1) return b;
    return 0;
}

static int minpoly(const int *g)
{
    int rows[32][33];
    int cur[16] = {0};
    cur[0] = 1;
    int vecs[33][32];
    for (int i = 0; i <= R; i++) {
        to_fp(cur, vecs[i]);
        fmul(cur, g, cur);
    }
    for (int i = 0; i < R; i++) {
        for (int k = 0; k < R; k++) rows[i][k] = vecs[k][i];
        rows[i][R] = vecs[R][i];
    }
    for (int c = 0; c < R; c++) {
        int piv = -1;
        for (int i = c; i < R; i++)
            if (rows[i][c] % p) { piv = i; break; }
        if (piv < 0) return 0;
        for (int k = 0; k <= R; k++) { int t = rows[c][k]; rows[c][k] = rows[piv][k]; rows[piv][k] = t; }
        int iv = modinv_p(rows[c][c] % p);
        for (int k = 0; k <= R; k++) rows[c][k] = rows[c][k] * iv % p;
        for (int i = 0; i < R; i++)
            if (i != c && rows[i][c]) {
                int f = rows[i][c];
                for (int k = 0; k <= R; k++) rows[i][k] = ((rows[i][k] - f * rows[c][k]) % p + p) % p;
            }
    }
    for (int k = 0; k < R; k++) H[k] = (pM - rows[k][R]) % pM;
    return 1;
}

static int vp64(int64_t x)
{
    if (x == 0) return M;
    int v = 0;
    while (x % p == 0) { x /= p; v++; }
    return v;
}

static int vgr(const int64_t *a)
{
    int v = M;
    for (int i = 0; i < R; i++) {
        int w = vp64(a[i]);
        if (w < v) v = w;
    }
    return v;
}

static int sdig(int64_t j)
{
    int s = 0;
    for (int e = 0; e < R; e++) { s += j % p; j /= p; }
    return s;
}

int main(int argc, char **argv)
{
    q = atoi(argv[1]);
    d = atoi(argv[2]);
    int maxP = argc > 3 ? atoi(argv[3]) : 1000000;
    int jac = argc > 4 ? atoi(argv[4]) : 0;
    int stride = argc > 5 ? atoi(argv[5]) : 1;
    int offset = argc > 6 ? atoi(argv[6]) : 0;
    int nirr = 0;
    p = q; r = 1;
    if (q == 4) { p = 2; r = 2; }
    if (q == 8) { p = 2; r = 3; }
    if (q == 9) { p = 3; r = 2; }
    if (q == 16) { p = 2; r = 4; }
    if (q == 25) { p = 5; r = 2; }
    if (q == 27) { p = 3; r = 3; }
    R = r * d;
    M = R + 2;
    pM = 1;
    for (int i = 0; i < M; i++) pM *= p;
    N = 1;
    for (int i = 0; i < d; i++) N *= q;
    Qcount = N;
    N -= 1;
    build_field();
    int *logt = malloc(sizeof(int) * (N + 1));
    int64_t *Z = malloc(sizeof(int64_t) * (size_t)N * R);
    int64_t Qp = 1;
    for (int i = 0; i < R; i++) Qp *= p;
    int nPdone = 0;
    for (int code = 0; code < Qcount && nPdone < maxP; code++) {
        int c = code;
        for (int i = 0; i < d; i++) { P[i] = c % q; c /= q; }
        P[d] = 1;
        if (P[0] == 0) continue;
        if (!irreducible()) continue;
        if (nirr++ % stride != offset) continue;
        int g[16], found = 0;
        for (int gc = q; gc < Qcount && !found; gc++) {
            int cc = gc;
            for (int i = 0; i < d; i++) { g[i] = cc % q; cc /= q; }
            for (int i = 0; i <= N; i++) logt[i] = -1;
            int x[16] = {0};
            x[0] = 1;
            int ok = 1;
            for (int a = 0; a < N; a++) {
                int e = encode(x);
                if (logt[e] >= 0) { ok = 0; break; }
                logt[e] = a;
                fmul(x, g, x);
            }
            if (ok) found = 1;
        }
        if (!found) { fprintf(stderr, "no primitive root\n"); return 1; }
        if (!minpoly(g)) { fprintf(stderr, "minpoly fail\n"); return 1; }
        int64_t y[32] = {0}, z[32];
        y[1] = 1;
        memcpy(z, y, sizeof(z));
        for (int i = 0; i < M + 1; i++) grpow(z, Qp, z);
        int64_t chk[32];
        grpow(z, N, chk);
        for (int i = 0; i < R; i++)
            if (chk[i] != (i == 0)) { fprintf(stderr, "teich fail\n"); return 1; }
        int64_t cur[32] = {0};
        cur[0] = 1;
        for (int m = 0; m < N; m++) {
            memcpy(Z + (size_t)m * R, cur, sizeof(int64_t) * R);
            grmul(cur, z, cur);
        }
        int Pc = encode(P);
        nPdone++;
        if (jac) {
            int bad = 0, tot = 0;
            for (int a = 1; a < N; a++)
                for (int b = 1; b < N; b++) {
                    if ((a + b) % N == 0) continue;
                    if ((a * 7 + b * 13) % jac) continue;
                    int64_t acc[32] = {0};
                    for (int e = 0; e <= N; e++) {
                        if (logt[e] < 0) continue;
                        int xs[16], cc = e;
                        for (int i = 0; i < d; i++) { xs[i] = cc % q; cc /= q; }
                        xs[0] = addt[1][negt[xs[0]]];
                        for (int i = 1; i < d; i++) xs[i] = negt[xs[i]];
                        int e2 = encode(xs);
                        if (logt[e2] < 0) continue;
                        int64_t m = ((-(int64_t)a * logt[e] - (int64_t)b * logt[e2]) % N + N) % N;
                        for (int i = 0; i < R; i++) acc[i] = (acc[i] + Z[m * R + i]) % pM;
                    }
                    int v = vgr(acc);
                    int pred = (sdig(a) + sdig(b) - sdig((a + b) % N)) / (p - 1);
                    tot++;
                    if (v != pred) bad++;
                }
            printf("JACOBI q=%d d=%d P=%d tested=%d mismatches=%d\n", q, d, Pc, tot, bad);
        }
        for (int j = 1; j < N; j++) {
            int64_t jj = j, mn = j;
            int osz = 1;
            for (;;) {
                jj = jj * p % N;
                if (jj == j) break;
                if (jj < mn) mn = jj;
                osz++;
            }
            if (mn != j) continue;
            int even = (j % (q - 1) == 0);
            int64_t cn[16][32];
            for (int n = 0; n < d; n++) {
                int64_t acc[32] = {0};
                int lo = 1;
                for (int i = 0; i < n; i++) lo *= q;
                for (int f = 0; f < lo; f++) {
                    int e = f + lo;
                    int m = (int)((((int64_t)(N - j)) * logt[e]) % N);
                    for (int i = 0; i < R; i++) acc[i] += Z[(size_t)m * R + i];
                }
                for (int i = 0; i < R; i++) cn[n][i] = acc[i] % pM;
            }
            int deg;
            int vals[16];
            if (even) {
                int64_t s[32] = {0};
                for (int n = 0; n < d; n++) {
                    for (int i = 0; i < R; i++) s[i] = (s[i] + cn[n][i]) % pM;
                    if (n < d - 1) vals[n] = vgr(s);
                }
                if (vgr(s) != M) { fprintf(stderr, "L(1)!=0 j=%d\n", j); return 1; }
                deg = d - 2;
            } else {
                for (int n = 0; n < d; n++) vals[n] = vgr(cn[n]);
                deg = d - 1;
            }
            printf("%d %d %d %d %d %d", q, d, Pc, j, osz, even);
            for (int n = 0; n <= deg; n++) printf(" %d", vals[n]);
            printf("\n");
        }
    }
    fprintf(stderr, "done q=%d d=%d primes=%d\n", q, d, nPdone);
    return 0;
}
