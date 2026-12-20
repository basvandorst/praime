#include "f2lib.h"
int main(void) {
    seed(11);
    for (int t = 0; t < 40; t++) {
        P2 L = zero(), F = zero();
        int d = 3 + rnd() % 8, k = 1 + rnd() % 12;
        for (int i = 1; i < d; i++) if (rnd() & 1) setbit(&L, i);
        setbit(&L, d);
        for (int i = 0; i < k; i++) if (rnd() & 1) setbit(&F, i);
        setbit(&F, k);
        P2 G = compose(&F, &L);
        print_poly(stdout, &G); printf(" %d\n", lam(&G));
    }
    return 0;
}
