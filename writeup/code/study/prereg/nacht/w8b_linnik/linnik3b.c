#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
typedef uint32_t u32;

static int NMAX;
static int MODEL_ONLY;
static uint8_t *comp;
static u32 *plist;
static long nprimes;
static long dstart[40];
static long Icnt[40];

static int deg(u64 x) { return 63 - __builtin_clzll(x); }
static u64 pmod(u64 a, u64 m) { int dm = deg(m); while (a && deg(a) >= dm) a ^= m << (deg(a) - dm); return a; }
static u64 pmul(u64 a, u64 b) { u64 r = 0; while (b) { if (b & 1) r ^= a; b >>= 1; a <<= 1; } return r; }
static u64 pmulmod(u64 a, u64 b, u64 m) { return pmod(pmul(pmod(a, m), pmod(b, m)), m); }
static u64 pgcd(u64 a, u64 b) { while (b) { u64 r = pmod(a, b); a = b; b = r; } return a; }
static int is_comp(u64 x) { return (comp[x >> 3] >> (x & 7)) & 1; }
static void set_comp(u64 x) { comp[x >> 3] |= 1 << (x & 7); }
static int is_irr(u64 x) { return x >= 2 && !is_comp(x); }

static int mobius(int n) { int r = 1; for (int p = 2; p * p <= n; p++) if (n % p == 0) { n /= p; if (n % p == 0) return 0; r = -r; } if (n > 1) r = -r; return r; }
static long irr_formula(int n) { long s = 0; for (int d = 1; d <= n; d++) if (n % d == 0) s += mobius(d) * (1L << (n / d)); return s / n; }

static void sieve(void) {
    u64 size = 1ULL << (NMAX + 1);
    comp = calloc(size / 8, 1);
    for (int d = 1; d <= NMAX / 2; d++)
        for (u64 p = 1ULL << d; p < 2ULL << d; p++) {
            if (is_comp(p)) continue;
            for (int e = d; e <= NMAX - d; e++) {
                u64 prod = p << e;
                set_comp(prod);
                for (u64 i = 1; i < (1ULL << e); i++) {
                    prod ^= p << __builtin_ctzll(i);
                    set_comp(prod);
                }
            }
        }
    long total = 0;
    for (int n = 1; n <= NMAX; n++) for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!is_comp(x)) total++;
    plist = malloc(sizeof(u32) * total);
    nprimes = 0;
    for (int n = 1; n <= NMAX; n++) {
        dstart[n] = nprimes;
        for (u64 x = 1ULL << n; x < 2ULL << n; x++) if (!is_comp(x)) plist[nprimes++] = (u32)x;
        Icnt[n] = nprimes - dstart[n];
        if (Icnt[n] != irr_formula(n)) { fprintf(stderr, "MOBIUS FAIL n=%d %ld %ld\n", n, Icnt[n], irr_formula(n)); exit(1); }
    }
    dstart[NMAX + 1] = nprimes;
    fprintf(stderr, "sieve ok to degree %d, %ld irreducibles, Moebius counts match\n", NMAX, nprimes);
}

static const double Aj[40] = {1, 2, 4, 4.6685, 6.0055, 7.0136, 7.9195, 9.0173, 9.9913, 11.0063, 12.0063, 13.0063, 14.0063, 15.0063, 16.0063, 17.0063, 18.0063, 19.0063, 20.0063, 21.0063, 22.0063, 23.0063, 24.0063, 25.0063, 26.0063, 27.0063, 28.0063, 29.0063, 30.0063, 31.0063, 32.0063};
static u64 Q3, Q1;
static uint8_t cop3[1 << 10], cop1[1 << 2];

typedef struct { double E[40]; double EG[40]; double logPM[40]; double EK[40]; double logPMK[40]; double EKG[40]; double *eK; int dq; } model_t;

static void model(u64 m, int D, u64 Q, uint8_t *cop, const uint8_t *unit, const uint8_t *early, long *Ip, model_t *out) {
    int dq = deg(Q);
    int R = 1 << dq;
    u64 Phi_mask = 1ULL << D;
    double *w = calloc(R, sizeof(double)), *u = calloc(R, sizeof(double)), *loge = calloc(R, sizeof(double));
    double *g = calloc(R, sizeof(double));
    int *isG = calloc(R, sizeof(int));
    for (u64 a = 1; a < Phi_mask; a++) {
        if (!unit[a]) continue;
        int r = (int)pmod(a, Q);
        u[r] += 1;
        if (!early[a]) w[r] += 1;
    }
    for (int r = 0; r < R; r++) isG[r] = (r & 1) && (__builtin_popcount(r) & 1);
    u64 mQ = pmod(m, Q);
    int coprime = pgcd(m, Q) == 1;
    long unitsQ = 0;
    for (int s = 0; s < R; s++) unitsQ += cop[s];
    double *logk = calloc(R, sizeof(double));
    out->dq = dq;
    out->eK = malloc(sizeof(double) * R * 40);
    for (int r = 0; r < R; r++) for (int k = 0; k < 40; k++) out->eK[r * 40 + k] = 1.0;
    double Wt = 0, Ut = 0, VT = 0, mus[40];
    for (int r = 0; r < R; r++) { Wt += w[r]; Ut += u[r]; }
    for (int n = 0; n < 40; n++) { out->E[n] = out->EG[n] = out->logPM[n] = out->EK[n] = out->logPMK[n] = NAN; }
    for (int k = D; k <= NMAX; k++) {
        int j = k - D;
        if (j < dq) {
            memset(g, 0, R * sizeof(double));
            for (u64 q = 1ULL << j; q < 2ULL << j; q++) {
                int x = (int)pmod(pmul(mQ, q), Q);
                for (int r = 0; r < R; r++) g[r] += cop[r ^ x];
            }
        } else if (coprime) {
            for (int r = 0; r < R; r++) g[r] = ldexp((double)unitsQ, j - dq);
        } else {
            memset(g, 0, R * sizeof(double));
            for (int s = 0; s < R; s++) {
                int x = (int)pmod(pmul(mQ, s), Q);
                for (int r = 0; r < R; r++) g[r] += cop[r ^ x];
            }
            for (int r = 0; r < R; r++) g[r] = ldexp(g[r], j - dq);
        }
        double denom = 0;
        for (int r = 0; r < R; r++) denom += u[r] * g[r];
        double p = Ip[k] / denom;
        double lp = log1p(-p);
        double mu = Ip[k] / Ut;
        mus[k] = mu;
        VT += mu * (1 - Aj[j] / k);
        for (int k0 = D; k0 < k; k0++) VT -= 2 * mus[k0] * (Aj[j + 1] - Aj[j]) / k;
        double nb = 0, nv = 0;
        for (int r = 0; r < R; r++) { logk[r] += p * g[r]; nb += u[r] * logk[r]; }
        nb /= Ut;
        for (int r = 0; r < R; r++) nv += u[r] * (logk[r] - nb) * (logk[r] - nb);
        nv /= Ut;
        double rho = (VT - nv) / nb;
        if (rho < 1e-12) rho = 1e-12;
        double EK = 0, LPK = 0, EKG = 0;
        for (int r = 0; r < R; r++) {
            if (w[r] == 0) continue;
            double le = rho < 1 - 1e-9 ? logk[r] / (1 - rho) * log(rho) : -logk[r];
            double e = exp(le);
            EK += w[r] * e;
            if (isG[r]) EKG += w[r] * e;
            LPK += w[r] * log1p(-e);
        }
        for (int r = 0; r < R; r++) out->eK[r * 40 + k] = rho < 1 - 1e-9 ? exp(logk[r] / (1 - rho) * log(rho)) : exp(-logk[r]);
        out->EK[k] = EK; out->logPMK[k] = LPK; out->EKG[k] = EKG;
        double E = 0, EG = 0, LP = 0;
        for (int r = 0; r < R; r++) {
            loge[r] += g[r] * lp;
            if (w[r] == 0) continue;
            double e = exp(loge[r]);
            E += w[r] * e;
            if (isG[r]) EG += w[r] * e;
            LP += w[r] * log1p(-e);
        }
        out->E[k] = E; out->EG[k] = EG; out->logPM[k] = LP;
    }
    free(w); free(u); free(loge); free(g); free(isG); free(logk);
}

static void process(u64 m, FILE *fo) {
    int D = deg(m);
    u64 NR = 1ULL << D;
    uint8_t *unit = calloc(NR, 1), *early = calloc(NR, 1), *first = calloc(NR, 1);
    long Phi = 0;
    for (u64 a = 1; a < NR; a++) if (pgcd(m, a) == 1) { unit[a] = 1; Phi++; }
    int mirr = is_irr(m);
    long Ip[40];
    for (int k = 1; k <= NMAX; k++) Ip[k] = Icnt[k];
    for (u64 a = 2; a < NR; a++) if (unit[a] && is_irr(a)) early[a] = 1;
    {
        u64 x = m;
        for (int d = 1; d <= D; d++)
            for (u64 p = 1ULL << d; p < 2ULL << d; p++)
                if (is_irr(p) && pmod(m, p) == 0) Ip[d]--;
        (void)x;
    }
    int hb = NMAX + 1 - D;
    u32 *T = malloc(sizeof(u32) << hb);
    u64 base[40];
    for (int b = 0; b < hb; b++) base[b] = pmod(1ULL << (D + b), m);
    T[0] = 0;
    for (u64 h = 1; h < (1ULL << hb); h++) T[h] = T[h & (h - 1)] ^ (u32)base[__builtin_ctzll(h)];
    u64 lowmask = NR - 1;
    long filled = 0, hist[40] = {0}, histG[40] = {0};
    u64 lastA = 0, lastP = 0;
    int M = -1;
    for (long i = 0; !MODEL_ONLY && i < nprimes && filled < Phi; i++) {
        u64 P = plist[i];
        u64 r = (P & lowmask) ^ T[P >> D];
        if (deg(P) < D) r = P;
        if (!unit[r] || first[r]) continue;
        int dP = deg(P);
        first[r] = (uint8_t)dP;
        filled++;
        hist[dP]++;
        if ((r & 1) && (__builtin_popcountll(r) & 1)) histG[dP]++;
        lastA = r; lastP = P; M = dP;
    }
    if (filled < Phi) M = -1;
    long nG = 0;
    for (u64 a = 1; a < NR; a++) if (unit[a] && (a & 1) && (__builtin_popcountll(a) & 1)) nG++;
    long fm = -1; double fe = -1;
    if (mirr) {
        fm = 0; fe = 0;
        for (u64 a = 1; a < NR; a++) if (first[a] && first[a] == first[pmulmod(a, a, m)]) fm++;
        for (int n = 0; n < 40; n++) fe += (double)hist[n] * hist[n] / Phi;
    }
    model_t S3, S1;
    model(m, D, Q3, cop3, unit, early, Ip, &S3);
    model(m, D, Q1, cop1, unit, early, Ip, &S1);
    long W = 0;
    for (u64 a = 1; a < NR; a++) if (unit[a] && !early[a]) W++;
    double EU[40], LPU[40], EKU[40], LPKU[40];
    double vr[40];
    for (int n = 0; n < 40; n++) vr[n] = NAN;
    double cv[40][40];
    double t3[40];
    for (int a1 = 0; a1 < 40; a1++) { t3[a1] = NAN; for (int b1 = 0; b1 < 40; b1++) cv[a1][b1] = NAN; }
    if (M > 0) {
        int nk = M - D + 1;
        int32_t *cnt = calloc(NR * nk, sizeof(int32_t));
        double mus[40];
        for (int k = D; k <= M; k++) {
            int32_t *c = cnt + (size_t)(k - D) * NR;
            long tot = 0;
            for (long i = dstart[k]; i < dstart[k + 1]; i++) {
                u64 P = plist[i];
                u64 r = (P & lowmask) ^ T[P >> D];
                if (!unit[r]) continue;
                c[r]++; tot++;
            }
            double mu = (double)tot / Phi, s2 = 0;
            mus[k] = mu;
            for (u64 a = 1; a < NR; a++) if (unit[a]) s2 += (c[a] - mu) * (c[a] - mu);
            vr[k] = s2 / Phi / mu;
        }
        for (int k = D; k <= M; k++) for (int k2 = k + 1; k2 <= M; k2++) {
            int32_t *c1 = cnt + (size_t)(k - D) * NR, *c2 = cnt + (size_t)(k2 - D) * NR;
            double sxy = 0;
            for (u64 a = 1; a < NR; a++) if (unit[a]) sxy += (c1[a] - mus[k]) * (c2[a] - mus[k2]);
            cv[k][k2] = sxy / Phi * k2 / mus[k];
        }
        for (int k = D; k <= M; k++) {
            double tm = 0, s2 = 0, s3 = 0;
            for (int kk = D; kk <= k; kk++) tm += mus[kk];
            for (u64 a = 1; a < NR; a++) {
                if (!unit[a]) continue;
                double tv = -tm;
                for (int kk = D; kk <= k; kk++) tv += cnt[(size_t)(kk - D) * NR + a];
                s2 += tv * tv; s3 += tv * tv * tv;
            }
            t3[k] = (s3 / Phi) / pow(s2 / Phi, 1.5);
        }
        free(cnt);
    }
    double le = 0;
    for (int k = D; k <= NMAX; k++) {
        double cand = ldexp((double)Phi, k - D);
        le += cand / Phi * log1p(-Ip[k] / cand);
        double e = exp(le);
        EU[k] = W * e;
        LPU[k] = W * log1p(-e);
    }
    double fx = -1;
    double mobs[6] = {0}, mexp[6] = {0};
    if (mirr) {
        fx = 0;
        double *pd = malloc(sizeof(double) * 40 * NR);
        for (u64 c = 1; c < NR; c++) {
            double *q = pd + 40 * c;
            for (int n = 0; n < 40; n++) q[n] = 0;
            if (early[c]) { q[deg(c)] = 1; continue; }
            int r = (int)pmod(c, Q3);
            double prev = 1;
            for (int n = D; n <= NMAX; n++) { double e = S3.eK[r * 40 + n]; q[n] = prev - e; prev = e; }
        }
        u64 tp[200]; tp[0] = 1; for (int i = 1; i < 200; i++) tp[i] = pmulmod(tp[i - 1], 2, m);
        u64 g1 = tp[2], g2 = tp[3], g3 = tp[5], g4 = tp[100], g5 = pmod(0x5A5A5 & (NR - 1), m) ? pmod(0x5A5A5 & (NR - 1), m) : 3, g6 = pmulmod(tp[1], 3, m);
        for (u64 a = 1; a < NR; a++) {
            u64 img[6] = {pmulmod(a, g1, m), pmulmod(a, g2, m), pmulmod(a, g3, m), pmulmod(a, g4, m), pmulmod(a, g5, m), pmulmod(a, g6, m)};
            for (int t2 = 0; t2 < 6; t2++) {
                u64 b = img[t2];
                double e = 0;
                for (int n = 0; n < 40; n++) e += pd[40 * a + n] * pd[40 * b + n];
                mexp[t2] += e;
                if (first[a] == first[b]) mobs[t2] += 1;
            }
        }
        fx = mexp[0];
        free(pd);
    }
    double nuu = 0, VU = 0, muu[40];
    for (int k = D; k <= NMAX; k++) {
        int j = k - D;
        double mu = (double)Ip[k] / Phi;
        muu[k] = mu;
        nuu += mu;
        VU += mu * (1 - Aj[j] / k);
        for (int k0 = D; k0 < k; k0++) VU -= 2 * muu[k0] * (Aj[j + 1] - Aj[j]) / k;
        double rho = VU / nuu;
        if (rho < 1e-12) rho = 1e-12;
        double e = exp(rho < 1 - 1e-9 ? nuu / (1 - rho) * log(rho) : -nuu);
        EKU[k] = W * e;
        LPKU[k] = W * log1p(-e);
    }
    fprintf(fo, "%llu %d %ld %d %d %llu %llu %ld %.3f %ld", (unsigned long long)m, D, Phi, mirr, M, (unsigned long long)lastA, (unsigned long long)lastP, fm, fe, nG);
    long cum = 0, cumG = 0;
    fprintf(fo, " | obs");
    for (int n = 1; n <= NMAX; n++) { cum += hist[n]; if (n >= D - 1) fprintf(fo, " %ld", Phi - cum); }
    fprintf(fo, " | obsG");
    for (int n = 1; n <= NMAX; n++) { cumG += histG[n]; if (n >= D - 1) fprintf(fo, " %ld", nG - cumG); }
    fprintf(fo, " | U"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", EU[n]);
    fprintf(fo, " | S1"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", S1.E[n]);
    fprintf(fo, " | S3"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", S3.E[n]);
    fprintf(fo, " | S3G"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", S3.EG[n]);
    fprintf(fo, " | LPU"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.6g", LPU[n]);
    fprintf(fo, " | LPS1"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.6g", S1.logPM[n]);
    fprintf(fo, " | LPS3"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.6g", S3.logPM[n]);
    fprintf(fo, " | KT"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", EKU[n]);
    fprintf(fo, " | ST"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", S3.EK[n]);
    fprintf(fo, " | LPKT"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.6g", LPKU[n]);
    fprintf(fo, " | LPST"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.6g", S3.logPMK[n]);
    fprintf(fo, " | STG"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", S3.EKG[n]);
    fprintf(fo, " | FX %.3f", fx);
    fprintf(fo, " | MAPS"); for (int t2 = 0; t2 < 6; t2++) fprintf(fo, " %.0f %.3f", mobs[t2], mexp[t2]);
    fprintf(fo, " | CV"); for (int k = D; k <= D + 6; k++) for (int k2 = k + 1; k2 <= D + 7; k2++) fprintf(fo, " %.4f", cv[k][k2]);
    fprintf(fo, " | SKEW"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.4f", t3[n]);
    fprintf(fo, " | VR"); for (int n = D; n <= NMAX; n++) fprintf(fo, " %.5f", vr[n]);
    fprintf(fo, "\n");
    free(S3.eK); free(S1.eK);
    free(T); free(unit); free(early); free(first);
}

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: linnik NMAX D mode [ncomp seed]\n mode: irr | comp\n"); return 1; }
    NMAX = atoi(argv[1]);
    int D = atoi(argv[2]);
    const char *mode = argv[3];
    sieve();
    Q1 = 0x6;
    Q3 = pmul(pmul(pmul(pmul(0x2, 0x3), 0x7), 0xB), 0xD);
    for (int s = 0; s < 1024; s++) cop3[s] = pgcd(Q3, s) == 1;
    for (int s = 0; s < 4; s++) cop1[s] = pgcd(Q1, s) == 1;
    if (!strcmp(mode, "model")) MODEL_ONLY = 1;
    if (!strcmp(mode, "irr") || MODEL_ONLY) {
        for (u64 m = 1ULL << D; m < 2ULL << D; m++) if (is_irr(m)) process(m, stdout);
    } else if (!strcmp(mode, "irrsample") || !strcmp(mode, "modelsample")) {
        MODEL_ONLY = !strcmp(mode, "modelsample");
        int nc = atoi(argv[4]);
        srand(atoi(argv[5]));
        int done = 0;
        while (done < nc) {
            u64 m = (1ULL << D) | (((u64)rand() << 16 ^ rand()) & ((1ULL << D) - 1));
            if (!is_irr(m)) continue;
            process(m, stdout);
            done++;
        }
    } else {
        int nc = atoi(argv[4]);
        srand(atoi(argv[5]));
        int done = 0;
        while (done < nc) {
            u64 m = (1ULL << D) | (((u64)rand() << 16 ^ rand()) & ((1ULL << D) - 1));
            if (is_irr(m)) continue;
            process(m, stdout);
            done++;
        }
    }
    return 0;
}
