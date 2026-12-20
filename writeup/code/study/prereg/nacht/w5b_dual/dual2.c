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

#define NPAIR 24
static int pair_q[NPAIR] = {3, 5, 7, 3, 5, 7, 7, 7, 11, 13, 31, 127, 127, 73, 19, 37, 41, 47, 59, 61, 67, 97, 103, 109};
static u64 pair_g[NPAIR] = {3, 3, 3, 7, 7, 7, 11, 13, 11, 13, 31, 11, 13, 73, 19, 37, 41, 47, 59, 61, 67, 97, 103, 109};
static int pair_gi[NPAIR];
static u64 *ptab[NPAIR];
static double *rtab[NPAIR];
static int npair_rough = NPAIR;
static double RZg[MAXG], RZ_all;
static u64 RFq[NQ], RF_all;

static int L, K, MODE;
static u64 S_odd, Pn, In, Dn, Cand;
static u64 PW[41], IW[41], DW[41], SW[41];
static double hist[NQ + 1][9];
static double hz[NQ + 1];
static u64 hf[9];
static double histW[41][5][9];
static u64 hfW[41][9];
static double hzW[41][5];
static u64 Pg[MAXG], Iq[NQ], Sq[NQ], Sg[MAXG], Sqg[NQ][MAXG];
static u64 TP[2], TD[2], TI[2], TDF[2], TIF[2], TDcand[2];
static u64 PalS, PalP, PalI, PalD;
static int zlev_of_idx[NQ + 1];

static int prev_valid;
static u64 prev_N;
static int prev_prime, prev_irr, prev_frough, prev_cand;

static int zlev(int zc) { return zlev_of_idx[zc]; }

static unsigned short rev16[65536];

static void init_rev(void)
{
    for (int b = 0; b < 65536; b++) {
        unsigned r = 0;
        for (int i = 0; i < 16; i++) if (b >> i & 1) r |= 1u << (15 - i);
        rev16[b] = (unsigned short)r;
    }
}

static int is_pal(u64 b)
{
    u64 r = ((u64)rev16[b & 65535] << 48) | ((u64)rev16[(b >> 16) & 65535] << 32) | ((u64)rev16[(b >> 32) & 65535] << 16) | rev16[b >> 48];
    return (r >> (64 - L)) == b;
}

static double cur_ilg;

static void process(u64 N, int prime, int zc, int dirr)
{
    int W = __builtin_popcountll(N);
    double ilg = cur_ilg;
    S_odd++;
    SW[W]++;
    hz[zc] += ilg;
    hzW[W][zlev(zc)] += ilg;
    if (prime) { Pn++; PW[W]++; }
    int cand = W & 1;
    int irr = 0, fc = 0;
    int pal = is_pal(N);
    if (MODE == 0) {
        for (int i = 0; i < NG; i++) {
            if (fmodg(N, i)) continue;
            Sg[i]++;
            for (int j = 0; j < NQ; j++)
                if (N % qs[j] == 0) Sqg[j][i]++;
        }
        for (int j = 0; j < NQ; j++)
            if (N % qs[j] == 0) Sq[j]++;
    }
    if (cand) {
        Cand++;
        fc = fcat_of(N);
        hf[fc]++;
        hfW[W][fc]++;
        hist[zc][fc] += ilg;
        histW[W][zlev(zc)][fc] += ilg;
        if (dirr || prime) irr = irreducible(N, K);
        if (irr) { In += dirr; IW[W] += dirr; }
        if (irr && dirr)
            for (int j = 0; j < NQ; j++)
                if (N % qs[j] == 0) Iq[j]++;
        if (prime && irr) { Dn++; DW[W]++; }
    }
    if (prime)
        for (int i = 0; i < NG; i++)
            if (fmodg(N, i) == 0) Pg[i]++;
    if (pal) {
        PalS++;
        PalP += prime;
        if (dirr) PalI += irr;
        PalD += prime && irr;
    }
    for (int p = 0; p < NPAIR && (MODE != 1 || prime); p++) {
        u64 r = N % pair_q[p];
        int s = fmodg(N, pair_gi[p]);
        u64 *t = ptab[p] + 4 * (r * 128 + s);
        t[0]++;
        t[1] += prime;
        if (dirr) t[2] += irr;
        t[3] += prime && irr;
    }
    int frough = cand && fc == 8;
    int zrough = zc == NQ;
    if (zrough) {
        RZ_all += ilg;
        for (int i = 0; i < NG; i++)
            if (fmodg(N, i) == 0) RZg[i] += ilg;
    }
    if (frough) {
        RF_all++;
        for (int j = 0; j < NQ; j++)
            if (N % qs[j] == 0) RFq[j]++;
    }
    if (zrough || frough)
        for (int p = 0; p < npair_rough; p++) {
            u64 r = N % pair_q[p];
            int s2 = fmodg(N, pair_gi[p]);
            double *t = rtab[p] + 3 * (r * 128 + s2);
            if (zrough) t[0] += ilg;
            if (frough) t[1] += 1;
            if (zrough && frough) t[2] += ilg;
        }
    if (prev_valid && prev_N == N - 2) {
        int c = (prev_N >> 1) & 1;
        if (prev_prime && prime) {
            TP[c]++;
            if (prev_irr && irr) TD[c]++;
            if (prev_frough && frough) TDF[c]++;
            if (prev_cand && cand) TDcand[c]++;
        }
        if (dirr && prev_irr && irr) TI[c]++;
        if (prev_frough && frough) TIF[c]++;
    }
    prev_valid = 1;
    prev_N = N;
    prev_prime = prime;
    prev_irr = irr;
    prev_frough = frough;
    prev_cand = cand;
}

static unsigned *bprimes;
static int nbp;

static void base_primes(u64 lim)
{
    char *c = calloc(lim + 1, 1);
    bprimes = malloc(sizeof(unsigned) * (lim / 2 + 10));
    nbp = 0;
    for (u64 i = 2; i <= lim; i++) {
        if (c[i]) continue;
        bprimes[nbp++] = (unsigned)i;
        for (u64 j = i * i; j <= lim; j += i) c[j] = 1;
    }
    free(c);
}

#define SEG (1 << 21)

static void run_range(u64 lo, u64 hi, int dirr)
{
    unsigned char *comp = malloc(SEG);
    unsigned char *spf = malloc(SEG);
    u64 lim = (u64)sqrt((double)hi) + 2;
    for (u64 s = lo | 1; s < hi; s += 2ULL * SEG) {
        u64 e = s + 2ULL * SEG;
        if (e > hi) e = hi;
        u64 n = (e - s + 1) / 2;
        memset(comp, 0, n);
        memset(spf, NQ, n);
        for (int j = NQ - 1; j >= 0; j--) {
            u64 p = qs[j];
            u64 st = (s + p - 1) / p * p;
            if (!(st & 1)) st += p;
            for (u64 m = st; m < e; m += 2 * p) spf[(m - s) / 2] = (unsigned char)j;
        }
        for (int i = 1; i < nbp; i++) {
            u64 p = bprimes[i];
            if (p > lim) break;
            u64 st = p * p;
            if (st < s) st = (s + p - 1) / p * p;
            if (!(st & 1)) st += p;
            for (u64 m = st; m < e; m += 2 * p) comp[(m - s) / 2] = 1;
        }
        for (u64 i = 0; i < n; i++) {
            u64 N = s + 2 * i;
            if ((i & 2047) == 0) cur_ilg = 1.0 / log((double)(N + 2048));
            int prime = !comp[i] && N > 1;
            if (!dirr && !prime && !(__builtin_popcountll(N) & 1)) {
                int W = __builtin_popcountll(N);
                double ilg = cur_ilg;
                S_odd++;
                SW[W]++;
                hz[spf[i]] += ilg;
                hzW[W][zlev(spf[i])] += ilg;
                if (is_pal(N)) PalS++;
                if (spf[i] == NQ) {
                    RZ_all += ilg;
                    for (int g = 0; g < NG; g++)
                        if (fmodg(N, g) == 0) RZg[g] += ilg;
                    for (int p = 0; p < npair_rough; p++) {
                        u64 r = N % pair_q[p];
                        int s2 = fmodg(N, pair_gi[p]);
                        rtab[p][3 * (r * 128 + s2)] += ilg;
                    }
                }
                prev_valid = 1; prev_N = N; prev_prime = 0; prev_irr = 0; prev_frough = 0; prev_cand = 0;
                continue;
            }
            process(N, prime, spf[i], dirr);
        }
    }
    free(comp);
    free(spf);
}

static u64 rng_state;
static u64 rng(void)
{
    rng_state += 0x9E3779B97F4A7C15ULL;
    u64 z = rng_state;
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void run_sample(u64 M, u64 seed)
{
    rng_state = seed;
    for (u64 t = 0; t < M; t++) {
        u64 N = (1ULL << K) | (rng() & ((1ULL << K) - 1)) | 1;
        int zc = NQ;
        for (int j = 0; j < NQ; j++)
            if (N % qs[j] == 0) { zc = j; break; }
        prev_valid = 0;
        cur_ilg = 1.0 / log((double)N);
        process(N, isprime64(N), zc, 1);
    }
}

static void dump(const char *path)
{
    FILE *o = fopen(path, "w");
    fprintf(o, "L %d K %d MODE %d\n", L, K, MODE);
    fprintf(o, "TOT S_odd %llu P %llu I %llu D %llu Cand %llu\n", S_odd, Pn, In, Dn, Cand);
    for (int w = 0; w <= L; w++)
        fprintf(o, "W %d %llu %llu %llu %llu\n", w, SW[w], PW[w], IW[w], DW[w]);
    for (int z = 0; z <= NQ; z++) {
        fprintf(o, "HIST %d %.10e", z, hz[z]);
        for (int f = 1; f <= 8; f++) fprintf(o, " %.10e", hist[z][f]);
        fprintf(o, "\n");
    }
    fprintf(o, "HF");
    for (int f = 1; f <= 8; f++) fprintf(o, " %llu", hf[f]);
    fprintf(o, "\n");
    for (int w = 0; w <= L; w++)
        for (int z = 0; z < 5; z++) {
            fprintf(o, "HW %d %d %.10e", w, z, hzW[w][z]);
            for (int f = 1; f <= 8; f++) fprintf(o, " %.10e", histW[w][z][f]);
            fprintf(o, "\n");
        }
    for (int w = 0; w <= L; w++) {
        fprintf(o, "HFW %d", w);
        for (int f = 1; f <= 8; f++) fprintf(o, " %llu", hfW[w][f]);
        fprintf(o, "\n");
    }
    for (int i = 0; i < NG; i++) fprintf(o, "G %d %llu %d Pg %llu Sg %llu\n", i, gs[i], gdeg[i], Pg[i], Sg[i]);
    for (int j = 0; j < NQ; j++) fprintf(o, "Q %d %d Iq %llu Sq %llu\n", j, qs[j], Iq[j], Sq[j]);
    if (MODE == 0)
        for (int j = 0; j < NQ; j++) {
            fprintf(o, "SQG %d", qs[j]);
            for (int i = 0; i < NG; i++) fprintf(o, " %llu", Sqg[j][i]);
            fprintf(o, "\n");
        }
    for (int c = 0; c < 2; c++)
        fprintf(o, "TWIN %d TP %llu TD %llu TI %llu TDF %llu TIF %llu TDcand %llu\n", c, TP[c], TD[c], TI[c], TDF[c], TIF[c], TDcand[c]);
    fprintf(o, "RZ %.10e", RZ_all);
    for (int i = 0; i < NG; i++) fprintf(o, " %.10e", RZg[i]);
    fprintf(o, "\nRF %llu", RF_all);
    for (int j = 0; j < NQ; j++) fprintf(o, " %llu", RFq[j]);
    fprintf(o, "\n");
    for (int p = 0; p < npair_rough; p++) {
        int dg = pdeg(pair_g[p]);
        for (int r = 0; r < pair_q[p]; r++)
            for (int s = 0; s < (1 << dg); s++) {
                double *t = rtab[p] + 3 * (r * 128 + s);
                if (t[0] > 0 || t[1] > 0) fprintf(o, "RPAIR %d %llu %d %d %.10e %.0f %.10e\n", pair_q[p], pair_g[p], r, s, t[0], t[1], t[2]);
            }
    }
    fprintf(o, "PAL S %llu P %llu I %llu D %llu\n", PalS, PalP, PalI, PalD);
    for (int p = 0; p < NPAIR; p++) {
        int dg = pdeg(pair_g[p]);
        for (int r = 0; r < pair_q[p]; r++)
            for (int s = 0; s < (1 << dg); s++) {
                u64 *t = ptab[p] + 4 * (r * 128 + s);
                if (t[0]) fprintf(o, "PAIR %d %llu %d %d %llu %llu %llu %llu\n", pair_q[p], pair_g[p], r, s, t[0], t[1], t[2], t[3]);
            }
    }
    fclose(o);
}

int main(int argc, char **argv)
{
    if (argc < 4) {
        fprintf(stderr, "usage: dual full|primes|sample|validate L out [M seed]\n");
        return 1;
    }
    init_sq();
    init_rev();
    init_lists();
    L = atoi(argv[2]);
    K = L - 1;
    set_degree(K);
    int levb[5] = {-1, 0, 2, 10, NQ - 1};
    for (int z = 0; z <= NQ; z++) {
        int lv = 0;
        for (int i = 1; i < 5; i++) if (z > levb[i]) lv = i;
        zlev_of_idx[z] = lv;
    }
    for (int p = 0; p < NPAIR; p++) {
        pair_gi[p] = -1;
        for (int i = 0; i < NG; i++) if (gs[i] == pair_g[p]) pair_gi[p] = i;
        if (pair_gi[p] < 0) { fprintf(stderr, "pair g %llu not irreducible\n", pair_g[p]); return 1; }
        ptab[p] = calloc((size_t)pair_q[p] * 128 * 4, sizeof(u64));
        rtab[p] = calloc((size_t)pair_q[p] * 128 * 3, sizeof(double));
    }
    if (!strcmp(argv[1], "validate")) {
        for (int k = 1; k <= 30; k++) {
            set_degree(k);
            u64 c = 0;
            if (k <= 22)
                for (u64 f = (1ULL << k); f < (2ULL << k); f++) c += irreducible(f, k);
            printf("deg %d irr %llu\n", k, c);
        }
        return 0;
    }
    base_primes(200000);
    u64 lo = 1ULL << K, hi = 2ULL << K;
    if (getenv("NPR")) npair_rough = atoi(getenv("NPR"));
    if (!strcmp(argv[1], "full")) { MODE = 0; run_range(lo, hi, 1); }
    else if (!strcmp(argv[1], "primes")) { MODE = 1; run_range(lo, hi, 0); }
    else if (!strcmp(argv[1], "fullfast")) { MODE = 3; run_range(lo, hi, 1); }
    else if (!strcmp(argv[1], "sample")) { MODE = 2; run_sample(strtoull(argv[4], 0, 10), strtoull(argv[5], 0, 10)); }
    dump(argv[3]);
    return 0;
}
