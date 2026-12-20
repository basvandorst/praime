#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
static int Q, HM;
static double *S2;
static int **fac, *nfac;
static double C3, C2;
static int gcd(int a, int b) { while (b) { int t = a % b; a = b; b = t; } return a < 0 ? -a : a; }
static double fp(int p, int nu, int k) { return (1.0 - (double)nu / p) * pow(1.0 - 1.0 / p, -k); }
static void setup(void) {
    int PL = 10000000;
    char *c = calloc(PL + 1, 1);
    C3 = 1; C2 = 1;
    for (long i = 2; i <= PL; i++) {
        if (c[i]) continue;
        for (long j = i * i; j <= PL; j += i) c[j] = 1;
        if (Q % i == 0 || i < 5) continue;
        C3 *= fp(i, 3, 3); C2 *= fp(i, 2, 2);
    }
    if (Q % 3) C2 *= fp(3, 2, 2);
    free(c);
    fac = malloc((HM + 1) * sizeof(int *)); nfac = calloc(HM + 1, sizeof(int));
    for (int n = 0; n <= HM; n++) fac[n] = malloc(12 * sizeof(int));
    for (int p = 5; p <= HM; p++) {
        int pr = 1;
        for (int d = 2; d * d <= p; d++) if (p % d == 0) { pr = 0; break; }
        if (!pr || Q % p == 0) continue;
        for (int n = p; n <= HM; n += p) fac[n][nfac[n]++] = p;
    }
    S2 = malloc((HM + 1) * sizeof(double)); S2[0] = 0;
    for (int d = 1; d <= HM; d++) {
        double v = C2;
        if (Q % 2) { if (d % 2) { S2[d] = 0; continue; } v *= fp(2, 1, 2); }
        if (Q % 3 && d % 3 == 0) v *= fp(3, 1, 2) / fp(3, 2, 2);
        for (int i = 0; i < nfac[d]; i++) { int p = fac[d][i]; v *= fp(p, 1, 2) / fp(p, 2, 2); }
        S2[d] = v;
    }
}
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
int main(int argc, char **argv) {
    Q = atoi(argv[1]); HM = atoi(argv[2]); int YLO = atoi(argv[3]), YHI = atoi(argv[4]);
    setup();
    if (YLO <= 2) printf("Q %d N %d\n", Q, HM);
    double *W = calloc(Q, sizeof(double));
    for (int y = YLO < 2 ? 2 : YLO; y <= YHI; y++) {
        memset(W, 0, Q * sizeof(double));
        for (int x = 1; x < y; x++) W[x % Q] += S3(x, y) - S2[x] - S2[y] - S2[y - x] + 2.0;
        printf("%d", y);
        for (int w = 0; w < Q; w++) printf(" %.10e", W[w]);
        printf(" %.10e\n", S2[y] - 1.0);
    }
    return 0;
}
