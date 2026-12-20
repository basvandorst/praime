#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
typedef uint32_t u32;

static int NMAX;
static uint8_t *comp;
static u32 *plist;
static long nprimes, dstart[40];

static int deg(u64 x) { return 63 - __builtin_clzll(x); }
static u64 pmod(u64 a, u64 m) { int dm = deg(m); while (a && deg(a) >= dm) a ^= m << (deg(a) - dm); return a; }
static int is_comp(u64 x) { return (comp[x >> 3] >> (x & 7)) & 1; }
static void set_comp(u64 x) { comp[x >> 3] |= 1 << (x & 7); }
static int is_irr(u64 x) { return x >= 2 && !is_comp(x); }

static void sieve(void) {
    u64 size = 1ULL << (NMAX + 1);
    comp = calloc(size / 8, 1);
    for (int d = 1; d <= NMAX / 2; d++)
        for (u64 p = 1ULL << d; p < 2ULL << d; p++) {
            if (is_comp(p)) continue;
            for (int e = d; e <= NMAX - d; e++) {
                u64 prod = p << e;
                set_comp(prod);
                for (u64 i = 1; i < (1ULL << e); i++) { prod ^= p << __builtin_ctzll(i); set_comp(prod); }
            }
        }
    long total = 0;
    for (int n = 1; n <= NMAX; n++) for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!is_comp(x)) total++;
    plist = malloc(sizeof(u32) * total);
    for (int n = 1; n <= NMAX; n++) {
        dstart[n] = nprimes;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!is_comp(x)) plist[nprimes++] = (u32)x;
    }
    dstart[NMAX + 1] = nprimes;
}



static u64 rng = 88172645463325252ULL;
static u64 xs(void) { rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17; return rng; }
static void hlmodel(int D, int D0) {
    u64 size = 1ULL << (NMAX + 1);
    uint8_t *rough = calloc(size / 8, 1);
    for (int d = 1; d <= D0; d++)
        for (u64 p = 1ULL << d; p < 2ULL << d; p++) {
            if (is_comp(p)) continue;
            for (int e = 1; e <= NMAX - d; e++) {
                u64 prod = p << e;
                rough[prod >> 3] |= 1 << (prod & 7);
                for (u64 i = 1; i < (1ULL << e); i++) { prod ^= p << __builtin_ctzll(i); rough[prod >> 3] |= 1 << (prod & 7); }
            }
        }
    u32 *nl = malloc(sizeof(u32) * (nprimes + 1000000));
    long cnt = 0, nds[40];
    for (int n = 1; n <= NMAX; n++) {
        nds[n] = cnt;
        long Ik = dstart[n + 1] - dstart[n];
        if (n < D) { for (long i = dstart[n]; i < dstart[n + 1]; i++) nl[cnt++] = plist[i]; continue; }
        long S = 0;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!((rough[x >> 3] >> (x & 7)) & 1)) S++;
        double p = (double)Ik / S;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++)
            if (!((rough[x >> 3] >> (x & 7)) & 1) && (xs() >> 11) * (1.0 / 9007199254740992.0) < p) nl[cnt++] = (u32)x;
        fprintf(stderr, "deg %d: I %ld survivors %ld kept %ld\n", n, Ik, S, cnt - nds[n]);
    }
    nds[NMAX + 1] = cnt;
    plist = nl;
    for (int n = 1; n <= NMAX + 1; n++) dstart[n] = nds[n];
    free(rough);
}

int main(int argc, char **argv) {
    int D = atoi(argv[1]);
    int J = atoi(argv[2]);
    int step = argc > 3 ? atoi(argv[3]) : 1;
    int D0 = atoi(argv[4]);
    rng += atoi(argv[5]);
    NMAX = D + J;
    sieve();
    hlmodel(D, D0);
    u64 Q = 1;
    {
        u64 fac[] = {2, 3, 7, 11, 13};
        for (int i = 0; i < 5; i++) {
            u64 r = 0, a = Q, b = fac[i];
            while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; }
            Q = r;
        }
    }
    u64 NR = 1ULL << D;
    int G = 1 << deg(Q);
    int *grp = malloc(sizeof(int) * NR);
    uint8_t *early = calloc(NR, 1);
    for (u64 a = 1; a < NR; a++) { grp[a] = (int)pmod(a, Q); early[a] = is_irr(a); }
    u32 *cum = malloc(sizeof(u32) * NR), *one = malloc(sizeof(u32) * NR);
    double *g1 = malloc(sizeof(double) * G), *g2 = malloc(sizeof(double) * G), *g3 = malloc(sizeof(double) * G);
    long *gn = malloc(sizeof(long) * G);
    int hb = NMAX + 1 - D;
    u32 *T = malloc(sizeof(u32) << hb);
    long idx = 0;
    for (u64 m = NR; m < 2 * NR; m++) {
        if (!is_irr(m)) continue;
        if (idx++ % step) continue;
        u64 base[40];
        for (int b = 0; b < hb; b++) base[b] = pmod(1ULL << (D + b), m);
        T[0] = 0;
        for (u64 h = 1; h < (1ULL << hb); h++) T[h] = T[h & (h - 1)] ^ (u32)base[__builtin_ctzll(h)];
        memset(cum, 0, sizeof(u32) * NR);
        printf("%llu %d", (unsigned long long)m, D);
        for (int k = D; k <= NMAX; k++) {
            memset(one, 0, sizeof(u32) * NR);
            for (long i = dstart[k]; i < dstart[k + 1]; i++) {
                u64 P = plist[i];
                u32 r = (u32)(P & (NR - 1)) ^ T[P >> D];
                one[r]++;
            }
            for (u64 a = 1; a < NR; a++) cum[a] += one[a];
            double s1 = 0, s2 = 0, s3 = 0, c1 = 0, c2 = 0, c3 = 0, n = 0;
            long E = 0;
            for (u64 a = 1; a < NR; a++) {
                if (early[a]) continue;
                double x = one[a], y = cum[a];
                s1 += x; s2 += x * x; s3 += x * x * x;
                c1 += y; c2 += y * y; c3 += y * y * y;
                n++;
                if (cum[a] == 0) E++;
            }
            for (int g = 0; g < G; g++) { g1[g] = g2[g] = g3[g] = 0; gn[g] = 0; }
            for (u64 a = 1; a < NR; a++) {
                if (early[a]) continue;
                int g = grp[a];
                double y = cum[a];
                g1[g] += y; g2[g] += y * y; g3[g] += y * y * y; gn[g]++;
            }
            double wn = 0, wk2 = 0, wk3 = 0, wmu = 0;
            for (int g = 0; g < G; g++) {
                double nn = gn[g];
                if (nn < 3) continue;
                double mu = g1[g] / nn;
                double m2 = g2[g] / nn - mu * mu;
                double m3 = g3[g] / nn - 3 * mu * g2[g] / nn + 2 * mu * mu * mu;
                double k2 = m2 * nn / (nn - 1);
                double k3 = m3 * nn * nn / ((nn - 1) * (nn - 2));
                wn += nn; wmu += nn * mu; wk2 += nn * k2; wk3 += nn * k3;
            }
            double mu1 = s1 / n, v1 = s2 / n - mu1 * mu1, t1 = s3 / n - 3 * mu1 * s2 / n + 2 * mu1 * mu1 * mu1;
            double muc = c1 / n, vc = c2 / n - muc * muc, tc = c3 / n - 3 * muc * c2 / n + 2 * muc * muc * muc;
            printf(" | %d %ld %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g %.6g", k, E, mu1, v1, t1, muc, vc, tc, wmu / wn, wk2 / wn, wk3 / wn);
        }
        printf("\n");
        fflush(stdout);
    }
    return 0;
}
