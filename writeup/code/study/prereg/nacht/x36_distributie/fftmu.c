#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <complex.h>

typedef double complex cplx;

static long X, L, M;
static cplx *tw;

static void fft(cplx *a, int inv)
{
    for (long i = 1, j = 0; i < M; i++) {
        long bit = M >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j ^= bit;
        if (i < j) { cplx t = a[i]; a[i] = a[j]; a[j] = t; }
    }
    for (long len = 2; len <= M; len <<= 1) {
        long half = len >> 1, stride = M / len;
        for (long i = 0; i < M; i += len)
            for (long k = 0; k < half; k++) {
                cplx w = inv ? conj(tw[k * stride]) : tw[k * stride];
                cplx u = a[i + k], v = a[i + k + half] * w;
                a[i + k] = u + v;
                a[i + k + half] = u - v;
            }
    }
}

static long double autocorr(signed char *f, long *R, cplx *z)
{
    for (long j = 0; j < M; j++) {
        long a = 2 * j, b = 2 * j + 1;
        z[j] = (a <= X ? f[a] : 0) + I * (b <= X ? f[b] : 0);
    }
    fft(z, 0);
    long double i4 = 0;
    for (long k = 0; k <= M / 2; k++) {
        long kk = (M - k) % M;
        cplx Zk = z[k], Zkk = z[kk];
        cplx Ek = (Zk + conj(Zkk)) / 2, Ok = (Zk - conj(Zkk)) / (2 * I);
        cplx Ekk = (Zkk + conj(Zk)) / 2, Okk = (Zkk - conj(Zk)) / (2 * I);
        cplx wk = cexp(-2.0 * M_PI * I * (double)k / (double)L), wkk = cexp(-2.0 * M_PI * I * (double)kk / (double)L);
        double p0 = creal((Ek + wk * Ok) * conj(Ek + wk * Ok)), p1 = creal((Ek - wk * Ok) * conj(Ek - wk * Ok));
        double q0 = creal((Ekk + wkk * Okk) * conj(Ekk + wkk * Okk)), q1 = creal((Ekk - wkk * Okk) * conj(Ekk - wkk * Okk));
        cplx ek = cexp(2.0 * M_PI * I * (double)k / (double)L), ekk = cexp(2.0 * M_PI * I * (double)kk / (double)L);
        if (kk == k) {
            i4 += (long double)p0 * p0 + (long double)p1 * p1;
            z[k] = (p0 + p1) + I * ek * (p0 - p1);
        } else {
            i4 += (long double)p0 * p0 + (long double)p1 * p1 + (long double)q0 * q0 + (long double)q1 * q1;
            z[k] = (p0 + p1) + I * ek * (p0 - p1);
            z[kk] = (q0 + q1) + I * ekk * (q0 - q1);
        }
    }
    fft(z, 1);
    for (long j = 0; j < M; j++) {
        long a = 2 * j, b = 2 * j + 1;
        if (a < X) R[a] = lround(creal(z[j]) / L);
        if (b < X) R[b] = lround(cimag(z[j]) / L);
    }
    return i4 / L;
}

int main(int argc, char **argv)
{
    if (argc < 3) { fprintf(stderr, "usage: fftmu x out [Q0list]\n"); return 1; }
    X = atol(argv[1]);
    L = 1; while (L < 2 * X + 2) L <<= 1;
    M = L / 2;
    signed char *mu = malloc(X + 2), *lam = malloc(X + 2), *mu2 = malloc(X + 2);
    int *rem = malloc((X + 1) * sizeof(int));
    for (long n = 0; n <= X; n++) { mu[n] = 1; lam[n] = 1; rem[n] = (int)n; }
    mu[0] = lam[0] = 0;
    for (long p = 2; p <= X; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= X; n += p) {
            int e = 0;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            mu[n] = e >= 2 ? 0 : -mu[n];
            if (e & 1) lam[n] = -lam[n];
        }
    }
    free(rem);
    for (long n = 0; n <= X; n++) mu2[n] = mu[n] * mu[n];
    tw = malloc(M / 2 * sizeof(cplx));
    for (long k = 0; k < M / 2; k++) tw[k] = cexp(-2.0 * M_PI * I * (double)k / (double)M);
    cplx *z = malloc(M * sizeof(cplx));
    long *R = malloc(X * sizeof(long)), *RL = malloc(X * sizeof(long)), *N2 = malloc(X * sizeof(long));
    long double i4m = autocorr(mu, R, z), i4l = autocorr(lam, RL, z), i4s = autocorr(mu2, N2, z);
    free(z);
    long Q = 0, Mm = 0, Ll = 0;
    for (long n = 1; n <= X; n++) { Q += mu2[n]; Mm += mu[n]; Ll += lam[n]; }
    long double Dm = ((long double)Q * Q - Q) / 2, Dl = ((long double)X * X - X) / 2;
    long double Tm = 0, Tl = 0, Sm = 0, Sl = 0, Dchk = 0, sN2sq = 0;
    for (long h = 1; h < X; h++) {
        Tm += (long double)R[h] * R[h]; Tl += (long double)RL[h] * RL[h];
        Sm += R[h]; Sl += RL[h]; Dchk += N2[h]; sN2sq += (long double)N2[h] * N2[h];
    }
    char fn[512];
    snprintf(fn, sizeof fn, "%s.txt", argv[2]);
    FILE *fo = fopen(fn, "w");
    fprintf(fo, "x %ld\nL %ld\nQ %ld\nmertens %ld\nliouville %ld\n", X, L, Q, Mm, Ll);
    fprintf(fo, "R0_check %ld %ld %ld\n", R[0] - Q, RL[0] - X, N2[0] - Q);
    fprintf(fo, "sumR_check_mu %.0Lf\nsumR_check_lam %.0Lf\nD_check %.0Lf\n", Sm - ((long double)Mm * Mm - Q) / 2, Sl - ((long double)Ll * Ll - X) / 2, Dchk - Dm);
    fprintf(fo, "T_mu %.0Lf\nT_mu_fourier %.3Lf\nT_lam %.0Lf\nT_lam_fourier %.3Lf\n", Tm, (i4m - (long double)Q * Q) / 2, Tl, (i4l - (long double)X * X) / 2);
    fprintf(fo, "D_mu %.0Lf\nD_lam %.0Lf\nkappa_mu %.9Lf\nkappa_lam %.9Lf\n", Dm, Dl, Tm / Dm, Tl / Dl);
    fprintf(fo, "sumN2sq %.0Lf\nI4_mu2 %.3Lf\n", sN2sq, i4s);
    fclose(fo);
    if (argc < 4) return 0;
    snprintf(fn, sizeof fn, "%s.rh", argv[2]);
    fo = fopen(fn, "wb");
    fwrite(R + 1, sizeof(long), X - 1, fo);
    fwrite(RL + 1, sizeof(long), X - 1, fo);
    fwrite(N2 + 1, sizeof(long), X - 1, fo);
    fclose(fo);
    return 0;
}
