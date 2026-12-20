#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

typedef unsigned long long u64;
typedef unsigned __int128 u128;

static u64 sq8[256];

static void init_sq(void)
{
    for (int b = 0; b < 256; b++) {
        u64 r = 0;
        for (int i = 0; i < 8; i++)
            if (b >> i & 1) r |= 1ULL << (2 * i);
        sq8[b] = r;
    }
}

static int pdeg(u64 a) { return a ? 63 - __builtin_clzll(a) : -1; }

static u64 sqrmod(u64 a, u64 f, int k)
{
    u128 s = 0;
    for (int j = 0; j < 8 && (a >> (8 * j)); j++)
        s |= (u128)sq8[(a >> (8 * j)) & 255] << (16 * j);
    for (int i = 2 * k - 2; i >= k; i--)
        if ((s >> i) & 1) s ^= (u128)f << (i - k);
    return (u64)s;
}

static u64 pgcd(u64 a, u64 b)
{
    while (b) {
        int da = pdeg(a), db = pdeg(b);
        while (da >= db) {
            a ^= b << (da - db);
            da = pdeg(a);
        }
        u64 t = a; a = b; b = t;
    }
    return a;
}

static int kprimes[8], nkp;

static void set_degree(int k)
{
    nkp = 0;
    int m = k;
    for (int p = 2; p <= m; p++)
        if (m % p == 0) {
            kprimes[nkp++] = p;
            while (m % p == 0) m /= p;
        }
}

static int irreducible(u64 f, int k)
{
    if (k == 1) return 1;
    u64 x = 2, pw[64];
    pw[0] = x;
    for (int i = 1; i <= k; i++) {
        x = sqrmod(x, f, k);
        pw[i] = x;
    }
    if (x != 2) return 0;
    for (int j = 0; j < nkp; j++) {
        u64 h = pw[k / kprimes[j]] ^ 2;
        if (pgcd(f, h) != 1) return 0;
    }
    return 1;
}

static u64 mulmod64(u64 a, u64 b, u64 m) { return (u128)a * b % m; }

static u64 powmod64(u64 a, u64 e, u64 m)
{
    u64 r = 1;
    a %= m;
    while (e) {
        if (e & 1) r = mulmod64(r, a, m);
        a = mulmod64(a, a, m);
        e >>= 1;
    }
    return r;
}

static int isprime64(u64 n)
{
    if (n < 2) return 0;
    static const u64 sp[] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    for (int i = 0; i < 12; i++) {
        if (n == sp[i]) return 1;
        if (n % sp[i] == 0) return 0;
    }
    u64 d = n - 1;
    int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod64(sp[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) {
            x = mulmod64(x, x, n);
            if (x == n - 1) { ok = 1; break; }
        }
        if (!ok) return 0;
    }
    return 1;
}

#define NQ 30
static int qs[NQ];
#define MAXG 64
static int NG;
static u64 gs[MAXG];
static int gdeg[MAXG];
static unsigned char gtab[MAXG][5][256];

static u64 polymod_small(u64 a, u64 g)
{
    int dg = pdeg(g);
    for (int i = pdeg(a); i >= dg; i--)
        if (a >> i & 1) a ^= g << (i - dg);
    return a;
}

static void init_lists(void)
{
    int n = 0;
    for (int p = 3; n < NQ; p += 2) {
        int ok = 1;
        for (int d = 3; d * d <= p; d += 2)
            if (p % d == 0) ok = 0;
        if (ok) qs[n++] = p;
    }
    NG = 0;
    for (int d = 1; d <= 7; d++) {
        set_degree(d);
        for (u64 g = (1ULL << d) | 1; g < (2ULL << d); g += 2) {
            if (d > 1 && !(__builtin_popcountll(g) & 1)) continue;
            if (!irreducible(g, d)) continue;
            gs[NG] = g;
            gdeg[NG] = d;
            NG++;
        }
    }
    for (int i = 0; i < NG; i++)
        for (int j = 0; j < 5; j++)
            for (int b = 0; b < 256; b++)
                gtab[i][j][b] = (unsigned char)polymod_small((u64)b << (8 * j), gs[i]);
}

static inline int fmodg(u64 f, int i)
{
    return gtab[i][0][f & 255] ^ gtab[i][1][(f >> 8) & 255] ^ gtab[i][2][(f >> 16) & 255]
         ^ gtab[i][3][(f >> 24) & 255] ^ gtab[i][4][(f >> 32) & 255];
}

static inline int fcat_of(u64 f)
{
    for (int i = 0; i < NG; i++)
        if (fmodg(f, i) == 0) return gdeg[i];
    return 8;
}


static int L, K;
static u64 pk_cnt[3][3][3];
static double sums[16];
static u64 csum[16];

static int berlekamp_r(u64 f, int k)
{
    u64 rows[64];
    u64 x = 1;
    for (int i = 0; i < k; i++) {
        rows[i] = x ^ (1ULL << i);
        x <<= 2;
        for (int j = k + 1; j >= k; j--)
            if (x >> j & 1) x ^= f << (j - k);
    }
    int rank = 0;
    for (int c = 0; c < k && rank < k; c++) {
        int piv = -1;
        for (int i = rank; i < k; i++) if (rows[i] >> c & 1) { piv = i; break; }
        if (piv < 0) continue;
        u64 t = rows[piv]; rows[piv] = rows[rank]; rows[rank] = t;
        for (int i = 0; i < k; i++) if (i != rank && (rows[i] >> c & 1)) rows[i] ^= rows[rank];
        rank++;
    }
    return k - rank;
}

static int mu_F(u64 f, int k)
{
    u64 d = (f >> 1) & 0x5555555555555555ULL;
    if (!d) return 0;
    if (pgcd(f, d) != 1) return 0;
    int r = berlekamp_r(f, k);
    return (r & 1) ? -1 : 1;
}

#define SEG (1 << 20)
static unsigned *bpr; static int nbpr;

int main(int argc, char **argv)
{
    init_sq();
    init_lists();
    L = atoi(argv[1]); K = L - 1; set_degree(K);
    u64 lo = (1ULL << K) | 1, hi = 2ULL << K;
    u64 lim = (u64)sqrt((double)hi) + 2;
    char *c = calloc(lim + 1, 1); bpr = malloc(4 * lim); nbpr = 0;
    for (u64 i = 2; i <= lim; i++) { if (c[i]) continue; bpr[nbpr++] = i; for (u64 j = i * i; j <= lim; j += i) c[j] = 1; }
    u64 *rem = malloc(8 * SEG); unsigned char *cnt = malloc(SEG), *sqf = malloc(SEG), *spf = malloc(SEG);
    for (u64 s = lo; s < hi; s += 2ULL * SEG) {
        u64 e = s + 2ULL * SEG; if (e > hi) e = hi;
        u64 n = (e - s + 1) / 2;
        for (u64 i = 0; i < n; i++) { rem[i] = s + 2 * i; cnt[i] = 0; sqf[i] = 1; spf[i] = NQ; }
        for (int j = 1; j < nbpr; j++) {
            u64 p = bpr[j];
            u64 st = (s + p - 1) / p * p; if (!(st & 1)) st += p;
            for (u64 m = st; m < e; m += 2 * p) {
                u64 i = (m - s) / 2;
                if (spf[i] == NQ && p <= 127) { for (int q = 0; q < NQ; q++) if (qs[q] == (int)p) { spf[i] = q; break; } }
                rem[i] /= p; cnt[i]++;
                if (rem[i] % p == 0) { sqf[i] = 0; while (rem[i] % p == 0) { rem[i] /= p; cnt[i]++; } }
            }
        }
        for (u64 i = 0; i < n; i++) {
            u64 N = s + 2 * i;
            if (rem[i] > 1) cnt[i]++;
            int muZ = sqf[i] ? ((cnt[i] & 1) ? -1 : 1) : 0;
            int prime = cnt[i] == 1;
            int W = __builtin_popcountll(N);
            int muF = mu_F(N, K);
            int irr = (W & 1) && muF == -1 && irreducible(N, K);
            int zr = spf[i] == NQ;
            int fr = (W & 1) && fcat_of(N) == 8;
            double ilg = 1.0 / log((double)N);
            pk_cnt[muZ + 1][muF + 1][0]++;
            if (prime) { csum[0]++; sums[0] += muF; csum[10] += muF != 0; }
            if (zr) { sums[1] += ilg; sums[2] += muF * ilg; sums[9] += (muF != 0) * ilg; }
            if (irr) { csum[3]++; sums[3] += muZ; csum[11] += muZ != 0; }
            if (fr) { csum[4]++; sums[4] += muZ; sums[12] += muZ != 0; }
            sums[5] += muZ * muF;
            sums[6] += (muZ != 0) * (muF != 0);
            if (W & 1) { sums[7] += muZ * muF; sums[8] += (muZ != 0) * (muF != 0); }
        }
    }
    printf("L %d P %llu sum_muF_primes %.0f sqfF_primes %llu | Zrough SZ %.6e sum_muF %.6e sqfF %.6e | I %llu sum_muZ_irr %.0f sqfZ_irr %llu | Frough %llu sum_muZ %.0f sqfZ %.0f | all sum_muZmuF %.0f both_sqf %.0f | oddW sum %.0f both_sqf %.0f\n",
           L, csum[0], sums[0], csum[10], sums[1], sums[2], sums[9], csum[3], sums[3], csum[11], csum[4], sums[4], sums[12], sums[5], sums[6], sums[7], sums[8]);
    return 0;
}
