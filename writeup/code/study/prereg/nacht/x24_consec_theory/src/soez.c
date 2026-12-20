#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static int Q, HM, ZC;
static double *S2;
static int **fac, *nfac;
static double C3, C2;

static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
static int adm(long x) { long r = ((x % Q) + Q) % Q; return gcd((int)r, Q) == 1; }
static double fp(int p, int nu, int k) { return (1.0 - (double)nu / p) * pow(1.0 - 1.0 / p, -k); }

static void setup(void) {
    int PL = 10000000;
    char *c = calloc(PL + 1, 1);
    C3 = 1; C2 = 1;
    for (long i = 2; i <= PL; i++) {
        if (c[i]) continue;
        for (long j = i * i; j <= PL; j += i) c[j] = 1;
        if (Q % i == 0 || i < 5 || (ZC && i > ZC)) continue;
        C3 *= fp(i, 3, 3);
        C2 *= fp(i, 2, 2);
    }
    if (Q % 3) C2 *= fp(3, 2, 2);
    free(c);
    fac = malloc((HM + 1) * sizeof(int *));
    nfac = calloc(HM + 1, sizeof(int));
    for (int n = 0; n <= HM; n++) fac[n] = malloc(12 * sizeof(int));
    for (int p = 5; p <= HM; p++) {
        int pr = 1;
        for (int d = 2; d * d <= p; d++) if (p % d == 0) { pr = 0; break; }
        if (!pr || Q % p == 0 || (ZC && p > ZC)) continue;
        for (int n = p; n <= HM; n += p) fac[n][nfac[n]++] = p;
    }
    S2 = malloc((HM + 1) * sizeof(double));
    S2[0] = 0;
    for (int d = 1; d <= HM; d++) {
        double v = C2;
        if (Q % 2) { if (d % 2) { S2[d] = 0; continue; } v *= fp(2, 1, 2); }
        if (Q % 3 && d % 3 == 0) v *= fp(3, 1, 2) / fp(3, 2, 2);
        for (int i = 0; i < nfac[d]; i++) { int p = fac[d][i]; v *= fp(p, 1, 2) / fp(p, 2, 2); }
        S2[d] = v;
    }
}

static double s2(int d) { if (d < 0) d = -d; return S2[d] - 1.0; }

static double S3(int x, int y) {
    if (Q % 2 && (x % 2 || y % 2)) return 0.0;
    double v = C3;
    if (Q % 2) v *= fp(2, 1, 3);
    int z = y - x;
    if (Q % 3) {
        int nu = 3;
        if (x % 3 == 0 && y % 3 == 0) nu = 1; else if (x % 3 == 0 || y % 3 == 0 || z % 3 == 0) nu = 2;
        if (nu == 3) return 0.0;
        v *= fp(3, nu, 3);
    }
    for (int i = 0; i < nfac[x]; i++) { int p = fac[x][i]; v *= (y % p == 0) ? fp(p, 1, 3) / fp(p, 3, 3) : fp(p, 2, 3) / fp(p, 3, 3); }
    for (int i = 0; i < nfac[y]; i++) { int p = fac[y][i]; if (x % p) v *= fp(p, 2, 3) / fp(p, 3, 3); }
    for (int i = 0; i < nfac[z]; i++) { int p = fac[z][i]; if (x % p) v *= fp(p, 2, 3) / fp(p, 3, 3); }
    return v;
}

static double u3(int x, int y) { return S3(x, y) - S2[x] - S2[y] - S2[y - x] + 2.0; }

int main(int argc, char **argv) {
    Q = atoi(argv[1]); ZC = atoi(argv[2]); argv++; argc--;
    int nL = argc - 2;
    double Lmax = 0;
    for (int i = 0; i < nL; i++) if (atof(argv[2 + i]) > Lmax) Lmax = atof(argv[2 + i]);
    HM = (int)((Lmax > 60 ? 36 : 45) * Lmax) + 10;
    setup();
    int phi = 0;
    for (int a = 1; a <= Q; a++) if (gcd(a, Q) == 1) phi++;
    double *G = calloc((size_t)Q * (HM + 1), sizeof(double));
    for (int n = 2; n <= HM; n++) {
        for (int cc = 0; cc < Q; cc++) {
            double add = 0;
            if (adm(cc - (n - 1))) for (int r = 1; r < n - 1; r++) if (adm(cc - r)) add += u3(r, n - 1);
            G[(size_t)cc * (HM + 1) + n] = G[(size_t)cc * (HM + 1) + n - 1] + add;
        }
    }
    double *rt = malloc((HM + 1) * sizeof(double));
    for (int li = 0; li < nL; li++) {
        double L = atof(argv[2 + li]);
        double c = (double)Q / (phi * L), al = 1 - c, k = c / al;
        printf("L %.6f q %d\n", L, Q);
        for (int a = 0; a < Q; a++) {
            if (gcd(a, Q) != 1) continue;
            double VR[64] = {0}, VR0[64] = {0}, Vlin[64] = {0}, VW[64] = {0}, VT[64] = {0}, VWa[64] = {0}, VTa[64] = {0}, VTb[64] = {0}, VTc[64] = {0}, VTd[64] = {0};
            memset(rt, 0, (HM + 1) * sizeof(double));
            double P0 = 0, Qs = 0, R2 = 0, E2 = 0, F3 = 0;
            int N = 0;
            for (int h = 1; h <= HM; h++) {
                if (h >= 2) {
                    int tn = h - 1;
                    if (adm(a + tn)) {
                        double rn = 0;
                        for (int t = 1; t < tn; t++) if (adm(a + t)) {
                            double s = s2(tn - t);
                            R2 += 2 * rt[t] * s + s * s;
                            rt[t] += s;
                            rn += s;
                            E2 += s * s;
                        }
                        rt[tn] = rn; R2 += rn * rn; Qs += rn;
                        P0 += s2(tn);
                        F3 += G[(size_t)(((a + tn) % Q + Q) % Q) * (HM + 1) + tn];
                        N++;
                    }
                }
                if (!adm(a + h)) continue;
                int b = (a + h) % Q;
                double Ph = 0, X0h = 0, Ar = 0, Br = 0, Ta = 0;
                for (int t = 1; t < h; t++) if (adm(a + t)) {
                    double s0 = s2(t), sh = s2(h - t);
                    Ph += sh; X0h += s0 * sh; Ar += s0 * rt[t]; Br += sh * rt[t];
                    Ta += u3(t, h);
                }
                double w = pow(al, N);
                double sh0 = s2(h);
                double lin = 1 + sh0 - k * (P0 + Ph) + k * k * Qs;
                double wick = k * k * sh0 * Qs + k * k * (P0 * Ph - X0h) - k * k * k * (P0 * Qs - Ar) - k * k * k * (Ph * Qs - Br) + k * k * k * k * 0.5 * (Qs * Qs - R2 + E2);
                double ta = -k * Ta;
                double tb = k * k * G[(size_t)(((-a) % Q + Q) % Q) * (HM + 1) + h];
                double tc = k * k * G[(size_t)b * (HM + 1) + h];
                double td = -k * k * k * F3;
                double xx = -k * P0, yy = -k * Ph, zz = k * k * Qs;
                VR[b] += w * ((1 + xx + tb) * (1 + yy + tc) + sh0 + ta) * exp(zz + td);
                VR0[b] += w * ((1 + xx) * (1 + yy) + sh0) * exp(zz);
                Vlin[b] += w * lin; VW[b] += w * wick; VT[b] += w * (ta + tb + tc + td);
                VTa[b] += w * ta; VTb[b] += w * tb; VTc[b] += w * tc; VTd[b] += w * td;
            }
            for (int b = 0; b < Q; b++) if (gcd(b, Q) == 1)
                printf("%d %d %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e %.15e\n", a, b, Vlin[b], VW[b], VT[b], VTa[b], VTb[b], VTc[b], VTd[b], VR0[b], VR[b]);
        }
    }
    return 0;
}
