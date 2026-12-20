#include "f2lib.h"
int main(void) {
    for (int n = 1; n <= 16; n++) {
        long s = 0, irr = 0;
        for (uint64_t c = 0; c < (1ULL << n); c++) {
            P2 f = from_u64(c | (1ULL << n));
            s += lam(&f);
            irr += is_irred(&f);
        }
        long pred = (n % 2 == 0) ? (1L << (n / 2)) : -(1L << ((n + 1) / 2));
        long mob = 0;
        for (int dd = 1; dd <= n; dd++) if (n % dd == 0) {
            int m = n / dd, mu = 1, x = m;
            for (int p = 2; p <= x; p++) if (x % p == 0) { x /= p; if (x % p == 0) { mu = 0; break; } mu = -mu; }
            mob += mu * (1L << dd);
        }
        printf("n=%d sum_lambda=%ld pred=%ld irreducibles=%ld pred=%ld\n", n, s, pred, irr, mob / n);
    }
    seed(5);
    for (int t = 0; t < 5; t++) {
        P2 f = zero();
        for (int i = 0; i < 300; i++) if (rnd() & 1) setbit(&f, i);
        setbit(&f, 300);
        print_poly(stdout, &f); printf(" %d\n", lam(&f));
    }
    return 0;
}
