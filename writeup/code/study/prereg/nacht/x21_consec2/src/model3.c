#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
#define MAXK 8
#define NQMAX 8
static const int QA[NQMAX] = {3,4,5,7,8,9,11,16};
static const int QT3[] = {3,4,5};
#define NQT 3

static double G[MAXK][NQMAX][16], C2[MAXK][NQMAX][16][16];
static double H2[MAXK][NQT][5][5], C3[MAXK][NQT][5][5][5];

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: model3 z nq n0 len logy1 [logy2 ...]\n"); return 1; }
    int z = atoi(argv[1]), nq = atoi(argv[2]);
    u64 n0 = strtoull(argv[3], 0, 10), len0 = strtoull(argv[4], 0, 10);
    int K = argc - 5;
    if (K > MAXK || nq > NQMAX) return 1;
    double rho[MAXK], om[MAXK], logy[MAXK];
    int pr[4096], npr = 0;
    for (int p = 2; p <= z; p++) { int ok = 1; for (int d = 2; d * d <= p; d++) if (p % d == 0) ok = 0; if (ok) pr[npr++] = p; }
    double dens = 1;
    for (int i = 0; i < npr; i++) dens *= 1.0 - 1.0 / pr[i];
    for (int k = 0; k < K; k++) { logy[k] = atof(argv[5 + k]); rho[k] = 1.0 / (logy[k] * dens); om[k] = 1.0 - rho[k]; }
    const u64 W = 20000;
    const u64 S = 1 << 22;
    uint8_t *seg = malloc(S);
    u64 start = n0 - W, end = n0 + len0;
    for (u64 b = start; b < end; b += S) {
        u64 len = (end - b < S) ? end - b : S;
        memset(seg, 0, len);
        for (int i = 0; i < npr; i++) {
            u64 p = pr[i];
            u64 j = (p - b % p) % p;
            for (; j < len; j += p) seg[j] = 1;
        }
        for (u64 j = 0; j < len; j++) {
            if (seg[j]) continue;
            u64 n = b + j;
            int count = n >= n0;
            int r[NQMAX];
            for (int t = 0; t < nq; t++) r[t] = (int)(n % QA[t]);
            for (int k = 0; k < K; k++) {
                double rk = rho[k], ok = om[k];
                for (int t = 0; t < NQT; t++) {
                    int q = QT3[t], c = r[t];
                    double *g = G[k][t];
                    if (count) for (int a = 0; a < q; a++) for (int bb = 0; bb < q; bb++) C3[k][t][a][bb][c] += rk * H2[k][t][a][bb];
                    for (int a = 0; a < q; a++) for (int bb = 0; bb < q; bb++) H2[k][t][a][bb] *= ok;
                    for (int a = 0; a < q; a++) H2[k][t][a][c] += rk * g[a];
                }
                for (int t = 0; t < nq; t++) {
                    int q = QA[t], c = r[t];
                    double *g = G[k][t];
                    if (count) for (int a = 0; a < q; a++) C2[k][t][a][c] += rk * g[a];
                    for (int a = 0; a < q; a++) g[a] *= ok;
                    g[c] += rk;
                }
            }
        }
    }
    for (int k = 0; k < K; k++) {
        printf("H %.10f z %d n0 %llu len %llu\n", logy[k], z, (unsigned long long)n0, (unsigned long long)len0);
        for (int t = 0; t < nq; t++) {
            int q = QA[t];
            printf("P %d", q);
            for (int a = 0; a < q; a++) for (int c = 0; c < q; c++) if (C2[k][t][a][c] > 0) printf(" %d,%d:%.17g", a, c, C2[k][t][a][c]);
            printf("\n");
        }
        for (int t = 0; t < NQT; t++) {
            int q = QT3[t];
            printf("T %d", q);
            for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++) if (C3[k][t][a][b][c] > 0) printf(" %d,%d,%d:%.17g", a, b, c, C3[k][t][a][b][c]);
            printf("\n");
        }
    }
    return 0;
}
