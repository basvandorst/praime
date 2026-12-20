#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static unsigned char *cb;
static long X;

static int comp_odd(long n)
{
    return cb[n >> 4] >> ((n >> 1) & 7) & 1;
}

static long gcdl(long a, long b)
{
    while (b) { long t = a % b; a = b; b = t; }
    return a;
}

int main(int argc, char **argv)
{
    if (argc < 4) { fprintf(stderr, "usage: lin x Q0 G\n"); return 1; }
    X = atol(argv[1]);
    long Q = atol(argv[2]);
    long G = atol(argv[3]);
    cb = calloc(X / 16 + 2, 1);
    cb[0] |= 1;
    for (long p = 3; p * p <= X; p += 2) {
        if (comp_odd(p)) continue;
        for (long q = p * p; q <= X; q += 2 * p) cb[q >> 4] |= 1 << ((q >> 1) & 7);
    }
    long *cls = malloc(Q * sizeof(long));
    long *ofc = malloc(Q * sizeof(long));
    long nc = 0;
    for (long a = 1; a < Q || (Q == 1 && a == 1); a += 1) {
        if (Q > 1 && gcdl(a, Q) != 1) continue;
        cls[a % Q] = nc; ofc[nc++] = a % Q;
        if (Q == 1) break;
    }
    double dens = (double)Q / nc;
    long double *acc = calloc(nc, sizeof(long double));
    double *tab = malloc((G + 1) * nc * sizeof(double));
    double *mid = malloc(G * sizeof(double));
    for (long k = 0; k < G; k++) mid[k] = ((double)k + 0.5) * (double)X / G;
    long k = 0;
    long pp_cap = 1 << 20, npp = 0;
    long *ppn = malloc(pp_cap * sizeof(long));
    double *ppl = malloc(pp_cap * sizeof(double));
    for (long p = 3; p * p <= X; p += 2) {
        if (comp_odd(p)) continue;
        for (long q = p * p; q <= X; ) {
            if (npp == pp_cap) { pp_cap *= 2; ppn = realloc(ppn, pp_cap * sizeof(long)); ppl = realloc(ppl, pp_cap * sizeof(double)); }
            ppn[npp] = q; ppl[npp] = log((double)p); npp++;
            if (q > X / p) break;
            q *= p;
        }
    }
    for (long i = 1; i < npp; i++) {
        long a = ppn[i]; double v = ppl[i]; long t = i - 1;
        while (t >= 0 && ppn[t] > a) { ppn[t + 1] = ppn[t]; ppl[t + 1] = ppl[t]; t--; }
        ppn[t + 1] = a; ppl[t + 1] = v;
    }
    long ip = 0;
    long double other = 0;
    for (long n = 1; n <= X; n += 2) {
        while (k < G && mid[k] < n) {
            for (long c = 0; c < nc; c++) {
                long a = ofc[c];
                double t = mid[k];
                long cnt = (Q == 1) ? (long)floor((t + 1) / 2) : (a <= t ? (long)floor((t - a) / Q) + 1 : 0);
                tab[k * nc + c] = (double)(acc[c] - dens * cnt);
            }
            k++;
        }
        double v = 0;
        if (n > 1 && !comp_odd(n)) v = log((double)n);
        while (ip < npp && ppn[ip] == n) { v = ppl[ip]; ip++; }
        if (v == 0) continue;
        long r = n % Q;
        if (Q > 1 && gcdl(r, Q) != 1) { other += v; continue; }
        acc[Q == 1 ? 0 : cls[r]] += v;
    }
    for (long c = 0; c < nc; c++) {
        long a = ofc[c];
        long cnt = (Q == 1) ? (X + 1) / 2 : (a <= X ? (X - a) / Q + 1 : 0);
        tab[G * nc + c] = (double)(acc[c] - dens * cnt);
    }
    long double s1 = 0, s2 = 0, s3 = 0;
    long double bins1[32];
    for (int b = 0; b < 32; b++) bins1[b] = 0;
    double *u = malloc(nc * sizeof(double)), *w = malloc(nc * sizeof(double));
    long nr = 0;
    long *rs = malloc(Q * sizeof(long));
    for (long r = 0; r < Q; r += (Q % 2 == 0 ? 2 : 1)) rs[nr++] = r;
    if (Q == 1) { nr = 1; rs[0] = 0; }
    unsigned char *cop = malloc(Q);
    for (long m = 0; m < Q; m++) cop[m] = (Q == 1) || gcdl(m, Q) == 1;
    unsigned char *cp1 = malloc(nr * nc), *cp2 = malloc(nr * nc);
    for (long ir = 0; ir < nr; ir++) for (long c = 0; c < nc; c++) {
        long r = rs[ir], a = ofc[c];
        cp1[ir * nc + c] = cop[(a + r) % Q];
        cp2[ir * nc + c] = cop[((a - r) % Q + Q) % Q];
    }
    for (long kk = 0; kk < G; kk++) {
        for (long c = 0; c < nc; c++) {
            u[c] = tab[(G - 1 - kk) * nc + c];
            w[c] = tab[G * nc + c] - tab[kk * nc + c];
        }
        long double cell = 0, cell1 = 0;
        for (long ir = 0; ir < nr; ir++) {
            double e = 0, e1 = 0;
            const unsigned char *p1 = cp1 + ir * nc, *p2 = cp2 + ir * nc;
            for (long c = 0; c < nc; c++) {
                e += p1[c] * u[c];
                e1 += p2[c] * w[c];
            }
            double tot = dens * (e + e1);
            cell += (long double)tot * tot;
            cell1 += (long double)dens * e * dens * e1;
        }
        double len = (double)X / G;
        s1 += cell * (len / 2.0) / nr;
        bins1[kk * 32 / G] += cell * (len / 2.0) / nr;
        s3 += cell1 * (len / 2.0) / nr;
    }
    long double psum = 0;
    for (long c = 0; c < nc; c++) psum += tab[G * nc + c];
    for (int b = 0; b < 32; b++) printf("linbin %d %.10Le\n", b, bins1[b]);
    printf("x %ld\nQ0 %ld\nG %ld\nnclasses %ld\nsumElin2 %.10Le\nsumcross_uw %.10Le\nDelta_x_total %.6Lf\nother_classes %.6Lf\n", X, Q, G, nc, s1, s3, psum, other);
    return 0;
}
