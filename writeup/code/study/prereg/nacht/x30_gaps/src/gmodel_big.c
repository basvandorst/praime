#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
#define MAXK 10
#define GW 400
#define JG 100
#define MARG 6000
#define MW 200

static double M[MAXK][GW / 2 + 1], JJ[MAXK][JG / 2 + 1][JG / 2 + 1], EQ[MAXK];
static u64 HM[GW / 2 + 1][MW], HE[MW][MW];
static uint32_t HJ[JG / 2 + 1][JG / 2 + 1][JG / 2 + 1][JG / 2 + 1];
static double T0[MAXK], T1a[MAXK], T1b[MAXK], T2a[MAXK], T2b[MAXK], T11[MAXK], Teq[MAXK];

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: gmodel z n0 len logy1 [logy2 ...]\n"); return 1; }
    int z = atoi(argv[1]);
    u64 n0 = strtoull(argv[2], 0, 10), len0 = strtoull(argv[3], 0, 10);
    int K = argc - 4;
    if (K > MAXK) return 1;
    static int pr[20000], npr = 0;
    for (int p = 2; p <= z; p++) { int ok = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) ok = 0; if (ok) pr[npr++] = p; }
    double dens = 1;
    for (int i = 0; i < npr; i++) dens *= 1.0 - 1.0 / pr[i];
    double rho[MAXK], be[MAXK], logy[MAXK], pw[MAXK][MW];
    for (int k = 0; k < K; k++) {
        logy[k] = atof(argv[4 + k]);
        rho[k] = 1.0 / (logy[k] * dens);
        be[k] = 1.0 - rho[k];
        pw[k][0] = 0;
        for (int m = 1; m < MW; m++) pw[k][m] = rho[k] * pow(be[k], m - 1);
    }
    const u64 S = 1 << 22;
    u64 ext = S + 2 * MARG;
    uint8_t *seg = malloc(ext);
    u64 *pos = malloc(sizeof(u64) * ext);
    double *B = malloc(sizeof(double) * ext), *C = malloc(sizeof(double) * ext);
    double *Bf = malloc(sizeof(double) * ext), *Cf = malloc(sizeof(double) * ext);
    u64 ncore = 0;
    int idx[GW / 2 + 1];
    memset(idx, 0, sizeof idx);
    for (u64 b = n0; b < n0 + len0; b += S) {
        u64 len = (n0 + len0 - b < S) ? n0 + len0 - b : S;
        u64 lo = b - MARG, n = len + 2 * MARG;
        memset(seg, 0, n);
        for (int i = 0; i < npr; i++) {
            u64 p = pr[i];
            for (u64 j = (p - lo % p) % p; j < n; j += p) seg[j] = 1;
        }
        u64 np = 0;
        for (u64 j = 0; j < n; j++) if (!seg[j]) pos[np++] = lo + j;
        for (int k = 0; k < K; k++) {
            double bk = be[k], ik = 1.0 / (1.0 - bk), r = rho[k];
            B[0] = C[0] = 0;
            for (u64 i = 1; i < np; i++) {
                double d = (double)(pos[i] - pos[i - 1]);
                B[i] = d * ik + bk * B[i - 1];
                C[i] = d * d * ik + 2 * d * bk * B[i - 1] + bk * C[i - 1];
            }
            Bf[np - 1] = Cf[np - 1] = 0;
            for (u64 i = np - 1; i-- > 0;) {
                double d = (double)(pos[i + 1] - pos[i]);
                Bf[i] = d * ik + bk * Bf[i + 1];
                Cf[i] = d * d * ik + 2 * d * bk * Bf[i + 1] + bk * Cf[i + 1];
            }
            for (u64 i = 0; i < np; i++) {
                if (pos[i] < b || pos[i] >= b + len) continue;
                double mL = r * B[i], mR = r * Bf[i];
                T0[k] += r; T1a[k] += r * mL; T1b[k] += r * mR;
                T2a[k] += r * r * C[i]; T2b[k] += r * r * Cf[i]; T11[k] += r * mL * mR;
            }
        }
        for (u64 i = 0; i < np; i++) {
            if (pos[i] < b || pos[i] >= b + len) continue;
            ncore++;
            int gl[MW], gr[MW], nl = 0, nr = 0;
            for (int m = 1; m < MW; m++) { u64 g = pos[i] - pos[i - m]; if (g > GW) break; gl[m] = (int)g; nl = m; }
            for (int m = 1; m < MW; m++) { u64 g = pos[i + m] - pos[i]; if (g > GW) break; gr[m] = (int)g; nr = m; }
            for (int m = 1; m <= nl; m++) HM[gl[m] / 2][m]++;
            for (int m = 1; m <= nl; m++) idx[gl[m] / 2] = m;
            for (int t = 1; t <= nr; t++) { int a = idx[gr[t] / 2]; if (a) HE[a][t]++; }
            for (int m = 1; m <= nl; m++) idx[gl[m] / 2] = 0;
            for (int m = 1; m <= nl && gl[m] <= JG; m++)
                for (int t = 1; t <= nr && gr[t] <= JG; t++) HJ[gl[m] / 2][gr[t] / 2][m][t]++;
        }
    }
    for (int k = 0; k < K; k++) {
        double r = rho[k], *w = pw[k];
        for (int g = 1; g <= GW / 2; g++) for (int m = 1; m < MW; m++) M[k][g] += r * w[m] * (double)HM[g][m];
        for (int a = 1; a < MW; a++) for (int c = 1; c < MW; c++) if (HE[a][c]) EQ[k] += r * w[a] * w[c] * (double)HE[a][c];
        for (int g1 = 1; g1 <= JG / 2; g1++) for (int g2 = 1; g2 <= JG / 2; g2++) {
            double acc = 0;
            for (int a = 1; a <= g1; a++) for (int c = 1; c <= g2; c++) acc += w[a] * w[c] * (double)HJ[g1][g2][a][c];
            JJ[k][g1][g2] = r * acc;
        }
        Teq[k] = EQ[k];
    }
    for (int k = 0; k < K; k++) {
        printf("K %.10f z %d n0 %llu len %llu ncore %llu rho %.12g\n", logy[k], z, (unsigned long long)n0, (unsigned long long)len0, (unsigned long long)ncore, rho[k]);
        printf("S %.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", T0[k], T1a[k], T1b[k], T2a[k], T2b[k], T11[k], Teq[k]);
        printf("M");
        for (int g = 1; g <= GW / 2; g++) printf(" %.17g", M[k][g]);
        printf("\n");
        for (int a = 1; a <= JG / 2; a++) { printf("J %d", 2 * a); for (int c = 1; c <= JG / 2; c++) printf(" %.17g", JJ[k][a][c]); printf("\n"); }
    }
    return 0;
}
