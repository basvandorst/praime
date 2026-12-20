#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv)
{
    long X = atol(argv[1]);
    int *mu = malloc((X + 2) * sizeof(int)), *lam = malloc((X + 2) * sizeof(int));
    long *rem = malloc((X + 2) * sizeof(long));
    for (long n = 0; n <= X; n++) { mu[n] = 1; lam[n] = 1; rem[n] = n; }
    for (long p = 2; p <= X; p++) {
        if (rem[p] != p) continue;
        for (long n = p; n <= X; n += p) {
            int e = 0;
            while (rem[n] % p == 0) { rem[n] /= p; e++; }
            mu[n] = e >= 2 ? 0 : -mu[n];
            if (e & 1) lam[n] = -lam[n];
        }
    }
    for (long h = 1; h < X; h++) {
        long r = 0, n2 = 0, rl = 0;
        for (long n = 1; n + h <= X; n++) { r += mu[n] * mu[n + h]; n2 += mu[n] * mu[n] * mu[n + h] * mu[n + h]; rl += lam[n] * lam[n + h]; }
        printf("%ld %ld %ld %ld\n", h, r, n2, rl);
    }
    return 0;
}
