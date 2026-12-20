#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

typedef double complex cplx;

static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;

static long X, N, B, L, NB;
static unsigned char *cbits;
static cplx *tw;
static long npp;
static long *ppk;
static double *ppv;
static long *sp;
static long nsp;

static int is_comp(long k)
{
    return cbits[k >> 3] >> (k & 7) & 1;
}


static long ZT;
static double WZ, TWO_C2Z;
static long *zp; static long nzp;
static unsigned long long rs;
static unsigned long long sm64(void)
{
    unsigned long long z = (rs += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static double *wt;
static long *zres;

static void sieve(unsigned long long seed)
{
    cbits = calloc(N / 8 + 2, 1);
    zp = malloc((ZT + 8) * sizeof(long)); nzp = 0;
    unsigned char *c = calloc(ZT + 2, 1);
    for (long p = 3; p <= ZT; p += 2) {
        if (c[p]) continue;
        zp[nzp++] = p;
        for (long q = p * p; q <= ZT; q += 2 * p) c[q] = 1;
    }
    free(c);
    long double t2 = 2, wz = 2;
    for (long t = 0; t < nzp; t++) { long p = zp[t]; t2 *= (long double)p * (p - 2) / ((long double)(p - 1) * (p - 1)); wz *= (long double)p / (p - 1); }
    TWO_C2Z = (double)t2; WZ = (double)wz;
    rs = seed * 0x2545F4914F6CDD1DULL + 12345;
    for (int i = 0; i < 8; i++) sm64();
    char *res = getenv("RES");
    zres = calloc(nzp + 1, sizeof(long));
    long zpin = getenv("ZPIN") ? atol(getenv("ZPIN")) : 0;
    double thin = 1.0;
    long zfix = getenv("ZFIX") ? atol(getenv("ZFIX")) : 0;
    unsigned long long fixseed = getenv("FIXSEED") ? strtoull(getenv("FIXSEED"), 0, 10) : 0;
    long *fixb = calloc(nzp + 1, sizeof(long));
    if (zfix) {
        unsigned long long keep = rs;
        rs = fixseed * 0x9E3779B97F4A7C15ULL + 777;
        for (int i = 0; i < 8; i++) sm64();
        for (long t = 0; t < nzp && zp[t] <= zfix; t++) fixb[t] = fixseed ? (long)(sm64() % (unsigned long long)zp[t]) : (zp[t] - 1) / 2;
        rs = keep;
    }
    for (long t = 0; t < nzp; t++) {
        long p = zp[t], b;
        if (res) { b = strtol(res, &res, 10) % p; if (*res == ',') res++; }
        else b = (long)(sm64() % (unsigned long long)p);
        if (zpin && p <= zpin) b = (p - 1) / 2;
        if (zfix && p <= zfix) b = fixb[t];
        if (zpin && p > zpin) { thin *= (double)(p - 1) / p; continue; }
        zres[t] = b;
        for (long k = b; k < N; k += p) cbits[k >> 3] |= 1 << (k & 7);
    }
    if (zpin) {
        char *pm = getenv("PMODE");
        int logw = pm && pm[0] == 'L';
        if (logw) {
            wt = malloc(N * sizeof(double));
            double pz = 2; for (long t = 0; t < nzp && zp[t] <= zpin; t++) pz *= (double)zp[t] / (zp[t] - 1);
            for (long k = 0; k < N; k++) {
                if (is_comp(k)) continue;
                double q = pz / log((double)(2 * k + 1) + 2.0);
                if (q > 1) q = 1;
                double u = (sm64() >> 11) * (1.0 / 9007199254740992.0);
                if (u >= q) cbits[k >> 3] |= 1 << (k & 7); else wt[k] = pz / q;
            }
        } else {
            for (long k = 0; k < N; k++) {
                if (is_comp(k)) continue;
                double u = (sm64() >> 11) * (1.0 / 9007199254740992.0);
                if (u >= thin) cbits[k >> 3] |= 1 << (k & 7);
            }
        }
    }
    if (getenv("SELF")) { long cnt = 0; for (long k = 0; k < N; k++) if (!is_comp(k)) cnt++; WZ = 2.0 * (double)N / (double)cnt; }
    long lim = (long)sqrt((double)N) + 2;
    sp = malloc((lim + 8) * sizeof(long));
    nsp = 0;
    c = calloc(lim + 2, 1);
    for (long p = 3; p <= lim; p += 2) {
        if (c[p]) continue;
        sp[nsp++] = p;
        for (long q = p * p; q <= lim; q += 2 * p) c[q] = 1;
    }
    free(c);
}

static void fill(long a, double *buf)
{
    long lo = a * B;
    for (long i = 0; i < B; i++) {
        long k = lo + i;
        buf[i] = (k < N && !is_comp(k)) ? (wt ? wt[k] : WZ) : 0.0;
    }
}

static void fft(cplx *a, int inv)
{
    for (long i = 1, j = 0; i < L; i++) {
        long bit = L >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= L; len <<= 1) {
        long half = len >> 1, stride = L / len;
        for (long i = 0; i < L; i += len) {
            for (long k = 0; k < half; k++) {
                cplx w = inv ? conj(tw[k * stride]) : tw[k * stride];
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v;
                a[i + k + half] = u - v;
            }
        }
    }
}

static void spectrum(long a, cplx *F, double *buf)
{
    fill(a, buf);
    for (long i = 0; i < B; i++) F[i] = buf[i];
    for (long i = B; i < L; i++) F[i] = 0;
    fft(F, 0);
}

static void sblock(long lo, double *S, long *rem)
{
    for (long i = 0; i < B; i++) {
        long m = lo + i;
        if (m == 0) { rem[i] = 1; S[i] = 0; continue; }
        while (m % 2 == 0) m /= 2;
        rem[i] = m; S[i] = TWO_C2Z;
    }
    for (long t = 0; t < nsp; t++) {
        long p = sp[t];
        if (p > ZT) break;
        double f = (double)(p - 1) / (p - 2);
        long start = ((lo + p - 1) / p) * p;
        if (start == 0) start = p;
        for (long j = start; j < lo + B; j += p) {
            long i = j - lo;
            while (rem[i] % p == 0) rem[i] /= p;
            S[i] *= f;
        }
    }
    for (long i = 0; i < B; i++) if (rem[i] > 1 && rem[i] <= ZT) S[i] *= (double)(rem[i] - 1) / (rem[i] - 2);
}

int main(int argc, char **argv)
{
    if (argc < 6) { fprintf(stderr, "usage: null35 x outprefix log2B z seed\n"); return 1; }
    ZT = atol(argv[4]);
    X = atol(argv[1]);
    N = X / 2;
    B = 1L << atoi(argv[3]);
    L = 2 * B;
    NB = (N + B - 1) / B;
    sieve(strtoull(argv[5], 0, 10));
    tw = malloc(L / 2 * sizeof(cplx));
    for (long k = 0; k < L / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)L);
    double *buf = malloc(B * sizeof(double));
    long double sg = 0, sg2 = 0, sg4 = 0;
    long npr = 0;
    for (long a = 0; a < NB; a++) {
        fill(a, buf);
        for (long i = 0; i < B; i++) {
            double v = buf[i];
            sg += v; sg2 += (long double)v * v; sg4 += (long double)v * v * v * v;
            long k = a * B + i;
            if (v > 0) npr++;
        }
    }
    long double diag = (sg2 * sg2 - sg4) / 2;
    long double *Pp = malloc((N + 1) * sizeof(long double));
    Pp[0] = 0;
    for (long a = 0; a < NB; a++) {
        fill(a, buf);
        for (long i = 0; i < B; i++) { long k = a * B + i; if (k < N) Pp[k + 1] = Pp[k] + (buf[i] - 2.0); }
    }
    double *Sarr = calloc(N + 1, sizeof(double));
    double *Earr = calloc(N + 1, sizeof(double));
    long double binL2[32], binLE[32], binSW[32], binS2W[32], binHL2[32];
    memset(binL2, 0, sizeof binL2); memset(binLE, 0, sizeof binLE); memset(binSW, 0, sizeof binSW); memset(binS2W, 0, sizeof binS2W); memset(binHL2, 0, sizeof binHL2);
    cplx *Fa = malloc(L * sizeof(cplx)), *Fb = malloc(L * sizeof(cplx)), *P = malloc(L * sizeof(cplx));
    double *prev = malloc(B * sizeof(double)), *S = malloc(B * sizeof(double));
    long *rem = malloc(B * sizeof(long));
    long double sumR = 0, sumR2 = 0, sumX = 0, sumS2W2 = 0, sumSW = 0, sumE = 0, sumE2 = 0, sumS2W = 0;
    long double cE2[4] = {0, 0, 0, 0}, binE2[32], binS2W2[32];
    memset(binE2, 0, sizeof binE2); memset(binS2W2, 0, sizeof binS2W2);
    int NBIN = 32;
    for (long t = 0; t <= NB; t++) {
        for (long i = 0; i < L; i++) P[i] = 0;
        for (long a = 0; a + t < NB; a++) {
            spectrum(a, Fa, buf);
            if (t == 0) { for (long i = 0; i < L; i++) P[i] += conj(Fa[i]) * Fa[i]; continue; }
            spectrum(a + t, Fb, buf);
            for (long i = 0; i < L; i++) P[i] += conj(Fa[i]) * Fb[i];
        }
        if (t < NB) fft(P, 1);
        if (t > 0) {
            long tb = t - 1, lo = tb * B;
            sblock(lo, S, rem);
            for (long m = 0; m < B; m++) {
                long j = lo + m;
                if (j < 1 || j >= N) continue;
                double r = prev[m] + (t < NB ? creal(P[m + B]) / L : 0.0);
                double h = 2.0 * j, w = (double)X - h, hl = S[m] * w, e = r - hl;
                sumR += r; sumR2 += (long double)r * r;
                sumX += (long double)hl * e;
                sumS2W2 += (long double)hl * hl;
                sumSW += hl;
                sumS2W += (long double)S[m] * S[m] * w;
                sumE += e; sumE2 += (long double)e * e;
                int bb = (int)(h * NBIN / X); if (bb >= NBIN) bb = NBIN - 1;
                binE2[bb] += (long double)e * e;
                binS2W2[bb] += (long double)hl * hl;
                binSW[bb] += hl; binS2W[bb] += (long double)S[m] * S[m] * w;
                Sarr[j] = S[m]; Earr[j] = e;
                { long double l2 = 2 * (Pp[N - j] + Pp[N] - Pp[j]); binL2[bb] += l2 * l2; binLE[bb] += l2 * e; }
                cE2[((2 * j) % 3 == 0) * 2 + ((2 * j) % 5 == 0)] += (long double)e * e;
            }
        }
        if (t < NB) for (long m = 0; m < B; m++) prev[m] = creal(P[m]) / L;

    }
    long double sumRexact = (sg * sg - sg2) / 2;
    if (1) {
        long double *G0 = malloc(N * sizeof(long double)), *G1 = malloc(N * sizeof(long double));
        long double c0 = WZ / 2 - 1;
        G0[0] = c0; G1[0] = 0;
        for (long d = 1; d < N; d++) { long double c = Sarr[d] / 2 - 1; G0[d] = G0[d - 1] + c; G1[d] = G1[d - 1] + d * c; }
        for (long j = 1; j < N; j++) {
            long M = N - j;
            long double vl = M * c0 + 2 * (M * (G0[M - 1] - c0) - G1[M - 1]);
            long lo = j - M + 1 > 0 ? j - M + 1 : 0;
            long double g0l = lo > 0 ? G0[lo - 1] : 0, g1l = lo > 0 ? G1[lo - 1] : 0;
            long double vab = (M - j) * (G0[j] - g0l) + (G1[j] - g1l);
            vab += (M + j) * (G0[N - 1] - G0[j]) - (G1[N - 1] - G1[j]);
            if (M - j - 1 >= 1) vab += (M - j) * (G0[M - j - 1] - c0) - G1[M - j - 1];
            int bb = (int)(2.0 * j * NBIN / X); if (bb >= NBIN) bb = NBIN - 1;
            binHL2[bb] += 16 * (2 * vl + 2 * vab);
        }
    }
    if (argv[2][0] == '-') {
        int ed[5] = {0, 4, 9, 16, 32};
        printf("R %s %.12Le", argv[5], diag);
        long double *arr[4] = {binE2, binL2, binLE, binHL2};
        for (int q = 0; q < 4; q++) {
            long double tot = 0;
            for (int g = 0; g < 4; g++) { long double v = 0; for (int b = ed[g]; b < ed[g + 1]; b++) v += arr[q][b]; printf(" %.12Le", v); tot += v; }
            printf(" %.12Le", tot);
        }
        char *wl = getenv("WL");
        while (wl && *wl) {
            long W = strtol(wl, &wl, 10); if (*wl == ',') wl++;
            if (NB != 1) break;
            double dens = 2; long wp[16], wb[16]; int nw = 0;
            for (long t = 0; t < nzp; t++) if (W % zp[t] == 0) { dens *= (double)zp[t] / (zp[t] - 1); wp[nw] = zp[t]; wb[nw] = zres[t]; nw++; }
            for (long i = 0; i < L; i++) { Fa[i] = 0; Fb[i] = 0; }
            for (long k = 0; k < N; k++) {
                int ok = 1;
                for (int i = 0; i < nw; i++) if (k % wp[i] == wb[i]) { ok = 0; break; }
                double fs = ok ? dens : 0.0, fv = is_comp(k) ? 0.0 : WZ;
                Fa[k] = fv - fs; Fb[k] = fs;
            }
            fft(Fa, 0); fft(Fb, 0);
            for (long i = 0; i < L; i++) P[i] = conj(Fa[i]) * Fb[i];
            fft(P, 1);
            long double lw2 = 0, qw2 = 0, cell[4][2];
            for (int g = 0; g < 4; g++) { cell[g][0] = 0; cell[g][1] = 0; }
            for (long j = 1; j < N; j++) {
                double lw = (creal(P[j]) + creal(P[L - j])) / L;
                long double q2 = (long double)(Earr[j] - lw) * (Earr[j] - lw);
                lw2 += (long double)lw * lw; qw2 += q2;
                int bb = (int)(32 * j / N), g = bb < 4 ? 0 : bb < 9 ? 1 : bb < 16 ? 2 : 3;
                cell[g][j % 3 == 0] += q2;
            }
            printf(" W %ld %.12Le %.12Le", W, lw2, qw2);
            if (getenv("CELLS")) { printf(" C"); for (int g = 0; g < 4; g++) printf(" %.12Le %.12Le", cell[g][0], cell[g][1]); }
        }
        printf("\n");
        return 0;
    }
    char fn[512];
    snprintf(fn, sizeof fn, "%s.txt", argv[2]);
    FILE *fo = fopen(fn, "w");
    fprintf(fo, "x %ld\nblock %ld\nz %ld\nw %.15f\ntwoC2z %.15f\nseed %s\n", X, B, ZT, WZ, TWO_C2Z, argv[5]);
    fprintf(fo, "nprimes_odd %ld\n", npr);
    fprintf(fo, "psi_odd %.10Lf\n", sg);
    fprintf(fo, "sumL2 %.10Lf\n", sg2);
    fprintf(fo, "sumL4 %.10Lf\n", sg4);
    fprintf(fo, "diag %.10Le\n", diag);
    fprintf(fo, "sumR %.10Le\n", sumR);
    fprintf(fo, "sumR_exact %.10Le\n", sumRexact);
    fprintf(fo, "sumR_relerr %.3Le\n", sumR / sumRexact - 1);
    fprintf(fo, "sumR2 %.12Le\n", sumR2);
    fprintf(fo, "sumSW %.12Le\n", sumSW);
    fprintf(fo, "sumS2W %.12Le\n", sumS2W);
    fprintf(fo, "sumS2W2 %.12Le\n", sumS2W2);
    fprintf(fo, "sumX %.12Le\n", sumX);
    fprintf(fo, "sumE %.12Le\n", sumE);
    fprintf(fo, "sumE2 %.12Le\n", sumE2);
    fprintf(fo, "kappa %.9Lf\n", sumE2 / diag);
    fprintf(fo, "tX %.9Lf\n", sumX / diag);
    for (int c = 0; c < 4; c++) fprintf(fo, "classE2 %d %.12Le\n", c, cE2[c]);
    for (int b = 0; b < NBIN; b++) fprintf(fo, "bin %d %.12Le %.12Le %.12Le %.12Le %.12Le %.12Le %.12Le\n", b, binE2[b], binS2W2[b], binSW[b], binS2W[b], binL2[b], binLE[b], binHL2[b]);
    fclose(fo);
    return 0;
}
