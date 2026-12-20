#include <stdio.h>
#include <stdlib.h>
#include <quadmath.h>

typedef __float128 Q;

static Q zeta_q(int s)
{
    int N = 40;
    Q sum = 0;
    for (int n = 1; n < N; n++) sum += powq((Q)n, -s);
    Q Nq = N;
    sum += powq(Nq, 1 - s) / (s - 1) + powq(Nq, -s) / 2;
    static const double b2k[] = {1.0/6, -1.0/30, 1.0/42, -1.0/30, 5.0/66, -691.0/2730, 7.0/6, -3617.0/510, 43867.0/798, -174611.0/330};
    Q fact = 1, rising = s;
    Q term_pow = powq(Nq, -s - 1);
    for (int k = 1; k <= 10; k++) {
        fact *= (2 * k - 1) * (2 * k);
        Q b = b2k[k - 1];
        if (k == 6) b = -691.0Q / 2730;
        if (k == 8) b = -3617.0Q / 510;
        if (k == 9) b = 43867.0Q / 798;
        if (k == 10) b = -174611.0Q / 330;
        if (k == 1) b = 1.0Q / 6;
        if (k == 2) b = -1.0Q / 30;
        if (k == 3) b = 1.0Q / 42;
        if (k == 4) b = -1.0Q / 30;
        if (k == 5) b = 5.0Q / 66;
        if (k == 7) b = 7.0Q / 6;
        sum += b / fact * rising * term_pow;
        rising *= (Q)(s + 2 * k - 1) * (s + 2 * k);
        term_pow /= Nq * Nq;
    }
    return sum;
}

static int mu(int n)
{
    int m = 0;
    for (int p = 2; p * p <= n; p++) {
        if (n % p) continue;
        n /= p;
        if (n % p == 0) return 0;
        m++;
    }
    if (n > 1) m++;
    return m & 1 ? -1 : 1;
}

static Q primezeta(int k)
{
    Q s = 0;
    for (int n = 1; n * k <= 120; n++) {
        int u = mu(n);
        if (!u) continue;
        s += (Q)u / n * logq(zeta_q(n * k));
    }
    return s;
}

int main(int argc, char **argv)
{
    int M = 2000;
    char *isc = calloc(M + 1, 1);
    for (int p = 2; p * p <= M; p++) if (!isc[p]) for (int q = p * p; q <= M; q += p) isc[q] = 1;
    Q l4 = 0, l3 = 0, l2 = 0, lr = 0;
    for (int p = 5; p <= M; p++) {
        if (isc[p]) continue;
        Q u = 1.0Q / p;
        l4 += log1pq(-4 * u) - 4 * log1pq(-u);
        l3 += log1pq(-3 * u) - 3 * log1pq(-u);
        lr += log1pq(-4 * u) - 2 * log1pq(-2 * u);
    }
    for (int p = 3; p <= M; p++) {
        if (isc[p]) continue;
        Q u = 1.0Q / p;
        l2 += log1pq(-2 * u) - 2 * log1pq(-u);
    }
    for (int k = 2; k <= 40; k++) {
        Q pz = primezeta(k);
        for (int p = 2; p <= M; p++) if (!isc[p]) pz -= powq((Q)p, -k);
        Q c4 = (powq(4, k) - 4) / k, c3 = (powq(3, k) - 3) / k, c2 = (powq(2, k) - 2) / k;
        Q cr = (powq(4, k) - 2 * powq(2, k)) / k;
        l4 -= c4 * pz; l3 -= c3 * pz; l2 -= c2 * pz; lr -= cr * pz;
    }
    char buf[64];
    quadmath_snprintf(buf, 64, "%.30Qf", expq(l4)); printf("C4p %s\n", buf);
    quadmath_snprintf(buf, 64, "%.30Qf", expq(l3)); printf("C3p %s\n", buf);
    quadmath_snprintf(buf, 64, "%.30Qf", 2 * expq(l2)); printf("TWO_C2 %s\n", buf);
    quadmath_snprintf(buf, 64, "%.30Qf", expq(lr)); printf("RHOINF %s\n", buf);
    return 0;
}
