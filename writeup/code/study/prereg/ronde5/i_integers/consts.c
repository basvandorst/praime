#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>

int main(int argc, char **argv) {
    int64_t P = argc > 1 ? atoll(argv[1]) : 100000000;
    uint8_t *s = calloc(P / 2 + 1, 1);
    for (int64_t i = 3; i * i <= P; i += 2)
        if (!s[i / 2])
            for (int64_t j = i * i; j <= P; j += 2 * i) s[j / 2] = 1;
    long double lk = 0, l3 = 0, l2 = 0;
    for (int64_t p = 3; p <= P; p += 2) {
        if (s[p / 2]) continue;
        long double u = 1.0L / p;
        l2 += log1pl(-u * u / ((1 - u) * (1 - u)));
        if (p < 5) continue;
        lk += log1pl(-4 * u) - 2 * log1pl(-2 * u);
        l3 += log1pl(-3 * u) - 3 * log1pl(-u);
    }
    long double LP = logl((long double)P);
    long double tail = 1.0L / (P * LP) * (1 - 1 / LP + 2 / (LP * LP));
    long double kall = expl(lk - 4 * tail), c3 = expl(l3 - 3 * tail), c2 = expl(l2 - tail);
    printf("P %lld\n", (long long)P);
    printf("C2 %.18Lf\n", c2);
    printf("KALL %.18Lf\n", kall);
    printf("C3P %.18Lf\n", c3);
    printf("tailK %.3Le\n", 4 * tail);
    return 0;
}
