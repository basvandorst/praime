#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

static int deg(uint64_t a) { return 63 - __builtin_clzll(a); }

static uint64_t pgcd(uint64_t a, uint64_t b) {
    while (b) {
        while (a && deg(a) >= deg(b)) a ^= b << (deg(a) - deg(b));
        uint64_t t = a; a = b; b = t;
    }
    return a;
}

static int nfactors(uint64_t f, int n) {
    uint64_t rows[64];
    uint64_t r = 1, top = 1ULL << n;
    for (int i = 0; i < n; i++) {
        rows[i] = r ^ (1ULL << i);
        r <<= 1; if (r & top) r ^= f;
        r <<= 1; if (r & top) r ^= f;
    }
    int rank = 0;
    for (int bit = 0; bit < n && rank < n; bit++) {
        int piv = -1;
        for (int i = rank; i < n; i++) if ((rows[i] >> bit) & 1) { piv = i; break; }
        if (piv < 0) continue;
        uint64_t t = rows[piv]; rows[piv] = rows[rank]; rows[rank] = t;
        for (int i = 0; i < n; i++) if (i != rank && ((rows[i] >> bit) & 1)) rows[i] ^= rows[rank];
        rank++;
    }
    return n - rank;
}

static int n, k;
static long long cntI, cntQ, sumM, total, cntS;
static const uint64_t SMALL[6] = {7, 11, 13, 19, 25, 31};
static uint64_t pmod(uint64_t a, uint64_t b) { while (a && deg(a) >= deg(b)) a ^= b << (deg(a) - deg(b)); return a; }
static int pos[16];

static void visit(void) {
    uint64_t f = (1ULL << n) | 1;
    for (int j = 0; j < k; j++) f |= 1ULL << pos[j];
    total++;
    { int ok = 1; for (int s = 0; s < 6; s++) if (pmod(f, SMALL[s]) == 0) { ok = 0; break; } cntS += ok; }
    uint64_t d = 0;
    for (int i = 1; i <= n; i += 2) if ((f >> i) & 1) d |= 1ULL << (i - 1);
    if (d == 0) return;
    if (deg(pgcd(f, d)) > 0) return;
    cntQ++;
    int r = nfactors(f, n);
    sumM += (r & 1) ? -1 : 1;
    if (r == 1) cntI++;
}

static void rec(int j, int start) {
    if (j == k) { visit(); return; }
    for (int p = start; p <= n - 1 - (k - 1 - j); p++) { pos[j] = p; rec(j + 1, p + 1); }
}

int main(int argc, char **argv) {
    n = atoi(argv[1]);
    int w = atoi(argv[2]);
    k = w - 2;
    rec(0, 1);
    printf("%d %d total %lld irr %lld sqf %lld musum %lld nosmall %lld\n", n, w, total, cntI, cntQ, sumM, cntS);
    return 0;
}
