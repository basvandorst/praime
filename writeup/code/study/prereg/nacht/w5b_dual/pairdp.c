#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
static int pdeg(u64 a) { return a ? 63 - __builtin_clzll(a) : -1; }
static u64 pmod(u64 a, u64 g) { int dg = pdeg(g); for (int i = pdeg(a); i >= dg; i--) if (a >> i & 1) a ^= g << (i - dg); return a; }
static int irr(u64 g) { int d = pdeg(g); for (u64 h = 2; pdeg(h) <= d / 2; h++) if (pmod(g, h) == 0) return 0; return 1; }
static double cur[128 * 128], nxt[128 * 128];
static double pair_r(int L, int q, u64 g)
{
    int k = L - 1, dg = pdeg(g), G = 1 << dg;
    memset(cur, 0, sizeof(double) * q * G);
    cur[(1 % q) * G + pmod(1, g)] = 1;
    u64 tp = 1; int tq = 1;
    for (int i = 1; i <= k; i++) {
        tq = tq * 2 % q;
        tp = pmod(tp << 1, g);
        memset(nxt, 0, sizeof(double) * q * G);
        for (int r = 0; r < q; r++)
            for (int s = 0; s < G; s++) {
                double v = cur[r * G + s];
                if (v == 0) continue;
                if (i < k) nxt[r * G + s] += 0.5 * v;
                nxt[((r + tq) % q) * G + (s ^ (int)tp)] += (i < k ? 0.5 : 1.0) * v;
            }
        memcpy(cur, nxt, sizeof(double) * q * G);
    }
    double both = 0, zr = 0, fr = 0;
    for (int r = 0; r < q; r++)
        for (int s = 0; s < G; s++) {
            double v = cur[r * G + s];
            if (r) zr += v;
            if (s) fr += v;
            if (r && s) both += v;
        }
    return both / (zr * fr);
}
int main(int argc, char **argv)
{
    int L0 = atoi(argv[1]), L1 = atoi(argv[2]), qmax = atoi(argv[3]), dmax = atoi(argv[4]);
    int qs[64], nq = 0;
    for (int p = 3; p <= qmax; p += 2) { int ok = 1; for (int d = 3; d * d <= p; d += 2) if (p % d == 0) ok = 0; if (ok) qs[nq++] = p; }
    u64 gs[256]; int ng = 0;
    for (u64 g = 3; pdeg(g) <= dmax; g += 2) if (irr(g)) gs[ng++] = g;
    for (int L = L0; L <= L1; L++) {
        double lr = 1, l3 = 1, l7 = 1;
        double best = 0; int bq = 0; u64 bg = 0;
        for (int a = 0; a < nq; a++)
            for (int b = 0; b < ng; b++) {
                double r = pair_r(L, qs[a], gs[b]);
                lr *= r;
                if (qs[a] == 3 && gs[b] == 3) l3 = r;
                if (qs[a] == 7 && gs[b] == 7) l7 = r;
                if (r - 1 > best || 1 - r > best) { best = r > 1 ? r - 1 : 1 - r; bq = qs[a]; bg = gs[b]; }
            }
        printf("L %d Rpair %.6f r(3,t+1) %.6f r(7,t2+t+1) %.6f largest |r-1| %.6f at (%d,%llu)\n", L, 2 * lr, l3, l7, best, bq, bg);
    }
    return 0;
}
