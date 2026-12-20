#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

#define C2 0.6601618158468695739278121

static double S_of(int64_t h) {
    double s = 2 * C2;
    int64_t m = h;
    while (m % 2 == 0) m /= 2;
    for (int64_t p = 3; p * p <= m; p += 2) {
        if (m % p) continue;
        s *= (p - 1.0) / (p - 2.0);
        while (m % p == 0) m /= p;
    }
    if (m > 1) s *= (m - 1.0) / (m - 2.0);
    return s;
}

static const double GLX[8] = {-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                              0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363};
static const double GLW[8] = {0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                              0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763};

static double integ(double hi, double h, double width) {
    if (hi <= 2) return 0;
    double u0 = log(2.0), u1 = log(hi);
    int np = (int)ceil((u1 - u0) / width);
    if (np < 1) np = 1;
    double du = (u1 - u0) / np;
    long double tot = 0;
    for (int i = 0; i < np; i++) {
        double c = u0 + (i + 0.5) * du;
        for (int g = 0; g < 8; g++) {
            double u = c + 0.5 * du * GLX[g];
            double t = exp(u);
            tot += GLW[g] * 0.5 * du * t / (u * log(t + h));
        }
    }
    return (double)tot;
}

typedef struct { int64_t h; double A, M, S; } row;

static void report(const char *tag, row *r, int n, double x) {
    long double sE2 = 0, sM = 0, sA = 0, sEM = 0, sMM = 0, sE = 0;
    for (int i = 0; i < n; i++) {
        double E = r[i].A - r[i].M;
        sE2 += E * E; sM += r[i].M; sA += r[i].A; sEM += E * r[i].M; sMM += r[i].M * r[i].M; sE += E;
    }
    double lam = sE2 / sM;
    double coh = (sEM * sEM / sMM) / sM;
    int nb = 20;
    double bl[20], mean = 0;
    for (int b = 0; b < nb; b++) {
        long double e2 = 0, m = 0;
        for (int i = b * n / nb; i < (b + 1) * n / nb; i++) { double E = r[i].A - r[i].M; e2 += E * E; m += r[i].M; }
        bl[b] = e2 / m;
        mean += bl[b] / nb;
    }
    double var = 0;
    for (int b = 0; b < nb; b++) var += (bl[b] - mean) * (bl[b] - mean);
    double se = sqrt(var / (nb - 1) / nb);
    long double s3E2 = 0, s3M = 0, snE2 = 0, snM = 0;
    for (int i = 0; i < n; i++) {
        double E = r[i].A - r[i].M;
        if (r[i].h % 3 == 0) { s3E2 += E * E; s3M += r[i].M; } else { snE2 += E * E; snM += r[i].M; }
    }
    double L = log(x);
    printf("%s x=%.0f n_shifts=%d lambda=%.5f se_blocks=%.5f n(1-lambda)=%.3f sumA/sumM-1=%.3e meanE/sqrt(meanM)=%.4f coherent_part=%.5f lambda_minus_coherent=%.5f lambda_3|h=%.5f lambda_3nmid=%.5f\n",
           tag, x, n, lam, se, L * (1 - lam), (double)(sA / sM - 1), (double)(sE / n / sqrtl(sM / n)), coh, lam - coh,
           (double)(s3E2 / s3M), (double)(snE2 / snM));
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: lam short|full file\n"); return 1; }
    int full = !strcmp(argv[1], "full");
    FILE *f = fopen(argv[2], "r");
    char line[512];
    fgets(line, sizeof line, f);
    double x = 0;
    sscanf(line, "# x %lf", &x);
    int cap = 1 << 16, n = 0;
    row *ra = malloc(sizeof(row) * cap), *rb = malloc(sizeof(row) * cap);
    long long h;
    unsigned long long A1, A2;
    while (1) {
        int k = full ? fscanf(f, "%lld %llu %llu", &h, &A1, &A2) : fscanf(f, "%lld %llu", &h, &A1);
        if (k < (full ? 3 : 2)) break;
        if (n == cap) { cap *= 2; ra = realloc(ra, sizeof(row) * cap); rb = realloc(rb, sizeof(row) * cap); }
        double S = S_of(h);
        ra[n].h = h; ra[n].A = (double)A1; ra[n].S = S; ra[n].M = S * integ(x, (double)h, 0.25);
        if (full) { rb[n].h = h; rb[n].A = (double)A2; rb[n].S = S; rb[n].M = S * integ(x - h, (double)h, 0.25); }
        n++;
    }
    fclose(f);
    double chk = integ(x, 2.0, 0.25) / integ(x, 2.0, 0.02) - 1;
    printf("# quadrature check I(2,x) width 0.25 vs 0.02: %.3e\n", chk);
    report(full ? "full_prereg" : "short", ra, n, x);
    if (full) {
        int nb = 0;
        for (int i = 0; i < n; i++) if (rb[i].M > 0 && 2 * rb[i].h <= x) rb[nb++] = rb[i];
        report("full_box", rb, nb, x);
    }
    if (argc > 3) {
        FILE *o = fopen(argv[3], "w");
        for (int i = 0; i < n; i++) fprintf(o, "%lld %.17g %.17g %.17g\n", (long long)ra[i].h, ra[i].A, ra[i].M, ra[i].S);
        fclose(o);
    }
    return 0;
}
