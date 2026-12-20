#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef uint64_t u64;
typedef unsigned __int128 u128;
static u64 mulmod(u64 a, u64 b, u64 m) { return (u64)((u128)a * b % m); }
static u64 powmod(u64 a, u64 e, u64 m) { u64 r = 1; a %= m; while (e) { if (e & 1) r = mulmod(r, a, m); a = mulmod(a, a, m); e >>= 1; } return r; }
static int isprime(u64 n) {
    static const u64 bases[] = {2,3,5,7,11,13,17,19,23,29,31,37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) { if (n % bases[i] == 0) return n == bases[i]; }
    u64 d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod(bases[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int r = 1; r < s; r++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}
#define HMAX 4000
#define JM 51
static u64 HIST[HMAX/2+1], J[JM][JM];
int main(int argc, char **argv) {
    u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10);
    u64 cnt = 0, np = 0, last = 0, g1 = 0;
    u64 ng = 0, s1 = 0, s2 = 0, nt = 0, a1 = 0, b1 = 0, a2 = 0, b2 = 0, ab = 0, eq = 0;
    for (u64 n = lo | 1; n < hi; n += 2) {
        if (!isprime(n)) continue;
        cnt++;
        if (last) {
            u64 g = n - last;
            np++;
            if (g < HMAX) HIST[g / 2]++; else HIST[HMAX / 2]++;
            ng++; s1 += g; s2 += g * g;
            if (g1) {
                if (g1 < 2 * JM && g < 2 * JM) J[g1 / 2][g / 2]++;
                nt++; a1 += g1; b1 += g; a2 += g1 * g1; b2 += g * g; ab += g1 * g; eq += g1 == g;
            }
            g1 = g;
        }
        last = n;
    }
    printf("C %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu %llu\n", (unsigned long long)lo, (unsigned long long)ng, (unsigned long long)s1, (unsigned long long)s2, (unsigned long long)nt, (unsigned long long)a1, (unsigned long long)b1, (unsigned long long)a2, (unsigned long long)b2, (unsigned long long)ab, (unsigned long long)eq);
    printf("B %llu primes %llu pairs %llu lastprime %llu\n", (unsigned long long)hi, (unsigned long long)cnt, (unsigned long long)np, (unsigned long long)last);
    printf("H");
    for (int i = 0; i <= HMAX / 2; i++) if (HIST[i]) printf(" %d:%llu", 2 * i, (unsigned long long)HIST[i]);
    printf("\n");
    for (int a = 1; a < JM; a++) { printf("J %d", 2 * a); for (int c = 1; c < JM; c++) printf(" %llu", (unsigned long long)J[a][c]); printf("\n"); }
    return 0;
}
