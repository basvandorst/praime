#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>
typedef double complex cplx;
static const double TWO_C2 = 1.32032363169373914785562422002911155686524672056946682;
static long M; static int LG; static cplx *tw;
static void fft(cplx *a, int inv)
{
    for (long i = 1, j = 0; i < M; i++) {
        long bit = M >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= M; len <<= 1) {
        long half = len >> 1, step = M / len;
        for (long i = 0; i < M; i += len) {
            for (long k = 0; k < half; k++) {
                cplx w = tw[k * step];
                if (inv) w = conj(w);
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v; a[i + k + half] = u - v;
            }
        }
    }
    if (inv) { double s = 1.0 / M; for (long i = 0; i < M; i++) a[i] *= s; }
}
static long gcdl(long a, long b) { while (b) { long t = a % b; a = b; b = t; } return a; }
int main(int argc, char **argv)
{
    long X = atol(argv[1]);
    int nW = argc - 2; long Ws[16];
    for (int i = 0; i < nW; i++) Ws[i] = atol(argv[2 + i]);
    long N = (X + 1) / 2;
    M = 1; LG = 0; while (M < 2 * N) { M <<= 1; LG++; }
    unsigned char *cb = calloc(N / 8 + 2, 1);
    double *f = calloc(N, sizeof(double));
    for (long p = 3; p * p <= X; p += 2) {
        if (cb[(p >> 1) >> 3] >> ((p >> 1) & 7) & 1) continue;
        for (long q = p * p; q <= X; q += 2 * p) cb[(q >> 1) >> 3] |= 1 << ((q >> 1) & 7);
    }
    long np = 0; double psi = 0;
    for (long k = 1; k < N; k++) if (!(cb[k >> 3] >> (k & 7) & 1)) { f[k] = log((double)(2 * k + 1)); np++; }
    for (long p = 3; p * p <= X; p += 2) {
        if (cb[(p >> 1) >> 3] >> ((p >> 1) & 7) & 1) continue;
        double lp = log((double)p);
        for (long q = p * p; q <= X; ) { f[q >> 1] = lp; if (q > X / p) break; q *= p; }
    }
    free(cb);
    double *Sf = malloc(N * sizeof(double));
    for (long j = 0; j < N; j++) Sf[j] = TWO_C2;
    {
        unsigned char *c2 = calloc(N + 1, 1);
        for (long p = 3; p < N; p += 2) {
            if (c2[p]) continue;
            for (long q = 2 * p; q < N; q += p) c2[q] = 1;
            double r = (double)(p - 1) / (p - 2);
            for (long j = p; j < N; j += p) Sf[j] *= r;
        }
        free(c2);
    }
    double *P = malloc((N + 1) * sizeof(double));
    P[0] = 0;
    for (long k = 0; k < N; k++) { psi += f[k]; P[k + 1] = P[k] + (f[k] - 2); }
    tw = malloc((M / 2) * sizeof(cplx));
    for (long k = 0; k < M / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)M);
    cplx *A = malloc(M * sizeof(cplx)), *B = malloc(M * sizeof(cplx));
    for (long k = 0; k < M; k++) A[k] = k < N ? f[k] - 2 : 0;
    fft(A, 0);
    for (long k = 0; k < M; k++) B[k] = creal(A[k]) * creal(A[k]) + cimag(A[k]) * cimag(A[k]);
    fft(B, 1);
    double *E = malloc(N * sizeof(double)), *L2 = malloc(N * sizeof(double));
    double bE2[32] = {0}, bW1[32] = {0}, bL2[16][32], bLE[16][32];
    memset(bL2, 0, sizeof bL2); memset(bLE, 0, sizeof bLE);
    double sumR = 0;
    double cE2[4] = {0}, cW1[4] = {0}, cD[4] = {0}, cL2[16][4], cLE[16][4];
    memset(cL2, 0, sizeof cL2); memset(cLE, 0, sizeof cLE);
    for (long j = 1; j < N; j++) {
        long h = 2 * j;
        L2[j] = 2 * (P[N - j] + P[N] - P[j]);
        double R = creal(B[j]) + L2[j] + 4.0 * (N - j);
        sumR += R;
        E[j] = R - Sf[j] * (double)(X - h);
        int b = (int)(32.0 * h / X); if (b > 31) b = 31;
        bE2[b] += E[j] * E[j]; bW1[b] += 2 * Sf[j] * Sf[j] * (double)(X - h);
        bL2[0][b] += L2[j] * L2[j]; bLE[0][b] += L2[j] * E[j];
        { int c = (h % 3 == 0) * 2 + (h % 5 == 0); cE2[c] += E[j] * E[j]; cW1[c] += 2 * Sf[j] * Sf[j] * (double)(X - h); cL2[0][c] += L2[j] * L2[j]; cLE[0][c] += L2[j] * E[j]; }
    }
    printf("x %ld\nN %ld\nnprimes_odd %ld\npsi_odd %.10f\nsumR %.13e\nsumR_exact %.13e\n", X, N, np, psi, sumR, 0.0);
    double *G = malloc((N + 1) * sizeof(double));
    for (int iw = 0; iw < nW; iw++) {
        long W = Ws[iw];
        if (W == 2) continue;
        double dens = 1; { long w = W; for (long p = 2; p <= w; p++) if (w % p == 0) { dens *= (double)p / (p - 1); while (w % p == 0) w /= p; } }
        G[0] = 0;
        for (long k = 0; k < M; k++) {
            double g = 0;
            if (k < N) { g = (gcdl(2 * k + 1, W) == 1 ? dens : 0) - 2; G[k + 1] = G[k] + g; }
            B[k] = g;
        }
        fft(B, 0);
        for (long k = 0; k < M; k++) {
            double re = creal(A[k]) * creal(B[k]) + cimag(A[k]) * cimag(B[k]);
            double bb = creal(B[k]) * creal(B[k]) + cimag(B[k]) * cimag(B[k]);
            B[k] = 2 * re - 2 * bb;
        }
        fft(B, 1);
        for (long j = 1; j < N; j++) {
            long h = 2 * j;
            double L = L2[j] - 2 * (G[N - j] + G[N] - G[j]) + creal(B[j]);
            int b = (int)(32.0 * h / X); if (b > 31) b = 31;
            bL2[iw][b] += L * L; bLE[iw][b] += L * E[j];
            { int c = (h % 3 == 0) * 2 + (h % 5 == 0); cL2[iw][c] += L * L; cLE[iw][c] += L * E[j]; }
        }
    }
    for (long k = 0; k < M; k++) B[k] = k < N ? f[k] * f[k] : 0;
    fft(B, 0);
    for (long k = 0; k < M; k++) B[k] = creal(B[k]) * creal(B[k]) + cimag(B[k]) * cimag(B[k]);
    fft(B, 1);
    for (long j = 1; j < N; j++) { long h = 2 * j; cD[(h % 3 == 0) * 2 + (h % 5 == 0)] += creal(B[j]); }
    for (int c = 0; c < 4; c++) printf("class %d %.12e %.12e %.12e\n", c, cE2[c], cW1[c], cD[c]);
    for (int iw = 0; iw < nW; iw++) for (int c = 0; c < 4; c++) printf("lclass %ld %d %.10e %.10e\n", Ws[iw], c, cL2[iw][c], cLE[iw][c]);
    double tE = 0, tW = 0;
    for (int b = 0; b < 32; b++) { printf("bin %d %.10e %.10e\n", b, bE2[b], bW1[b]); tE += bE2[b]; tW += bW1[b]; }
    printf("sumE2 %.12e\nW1 %.12e\n", tE, tW);
    for (int iw = 0; iw < nW; iw++) {
        double a = 0, c = 0;
        for (int b = 0; b < 32; b++) { printf("lbin %ld %d %.10e %.10e\n", Ws[iw], b, bL2[iw][b], bLE[iw][b]); a += bL2[iw][b]; c += bLE[iw][b]; }
        printf("tot %ld L2/W1 %.5f  2LQ/W1 %.5f\n", Ws[iw], a / tW, 2 * (c - a) / tW);
    }
    return 0;
}
