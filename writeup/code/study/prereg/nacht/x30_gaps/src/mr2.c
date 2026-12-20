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
#define NQ 8
static const int QP[NQ] = {3,4,5,7,8,9,11,16};
static const int QT[3] = {3,4,5};
static u64 P[NQ][16][16], T[3][5][5][5];
int main(int argc, char **argv) {
    u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10);
    u64 cnt = 0, np = 0, last = 0, r1 = 0, r2 = 0; int have = 0;
    for (u64 n = lo | 1; n < hi; n += 2) {
        if (!isprime(n)) continue;
        cnt++; last = n;
        if (n <= 13) continue;
        if (have >= 1) { np++; for (int k = 0; k < NQ; k++) P[k][r1 % QP[k]][n % QP[k]]++; }
        if (have >= 2) for (int k = 0; k < 3; k++) T[k][r2 % QT[k]][r1 % QT[k]][n % QT[k]]++;
        r2 = r1; r1 = n; have++;
    }
    printf("B %llu primes %llu pairs %llu lastprime %llu\n", (unsigned long long)hi, (unsigned long long)cnt, (unsigned long long)np, (unsigned long long)last);
    for (int k = 0; k < NQ; k++) { int q = QP[k]; printf("P %d", q); for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) if (P[k][a][b]) printf(" %d,%d:%llu", a, b, (unsigned long long)P[k][a][b]); printf("\n"); }
    for (int k = 0; k < 3; k++) { int q = QT[k]; printf("T %d", q); for (int a = 0; a < q; a++) for (int b = 0; b < q; b++) for (int c = 0; c < q; c++) if (T[k][a][b][c]) printf(" %d,%d,%d:%llu", a, b, c, (unsigned long long)T[k][a][b][c]); printf("\n"); }
    return 0;
}
