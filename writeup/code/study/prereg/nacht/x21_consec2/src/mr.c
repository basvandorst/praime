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
int main(int argc, char **argv) {
    u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10);
    u64 cnt = 0, pairs[10][10] = {{0}}; int prev = -1;
    for (u64 n = lo | 1; n < hi; n += 2) {
        if (!isprime(n)) continue;
        cnt++;
        int r = (int)(n % 10);
        if (prev >= 0) pairs[prev][r]++;
        prev = r;
    }
    printf("primes %llu\nP 10", (unsigned long long)cnt);
    for (int a = 0; a < 10; a++) for (int b = 0; b < 10; b++) if (pairs[a][b]) printf(" %d,%d:%llu", a, b, (unsigned long long)pairs[a][b]);
    printf("\n");
    return 0;
}
