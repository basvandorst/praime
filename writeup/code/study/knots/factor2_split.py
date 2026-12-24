import math, sys, numpy as np
from sympy import mobius
def jacobi(a, n):
    a %= n; r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: r = -r
        a %= n
    return r if n == 1 else 0
def kron(d, l):
    r = 1
    while l % 2 == 0:
        l //= 2
        if d % 2 == 0: return 0
        r *= 1 if d % 8 in (1, 7) else -1
    return r * jacobi(d, l)
def phihat(y):
    z = 2 * math.pi * y; return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z**2 + 3)
F0 = 3 * math.sqrt(2 * math.pi)
for P0, u in ((100, 1.4), (100, 1.6), (150, 1.4), (150, 1.6)):
    Q = [p for p in range(5, P0 + 1) if p % 4 == 1 and all(p % d for d in range(2, int(p**0.5) + 1))]
    N = len(Q); P = Q[-1]; M = P ** u; KMAX = int(7.5 * M)
    W2 = sum(q**-0.5 for q in Q)**2 - sum(1 / q for q in Q)
    Den = N * 4 / math.pi**2 * M * F0 / 2
    sq = ns = 0.0
    for p in Q:
        for q in Q:
            if p == q: continue
            D = p * q
            for a in range(1, int(math.sqrt(KMAX)) + 2, 2):
                mu = int(mobius(a))
                if mu == 0 or math.gcd(a, D) > 1: continue
                X = M / a / a
                ells = np.arange(1, int(1.5 * D / X) + 60); chi = np.array([kron(D, int(l)) for l in ells])
                issq = np.array([math.isqrt(int(l))**2 == l for l in ells])
                t1 = chi * phihat(ells * X / D); t2 = chi * phihat(ells * X / (2 * D))
                pref = mu * X / math.sqrt(D)
                sq += pref * (t1[issq].sum() - 0.5 * kron(D, 2) * t2[issq].sum())
                ns += pref * (t1[~issq].sum() - 0.5 * kron(D, 2) * t2[~issq].sum())
    print('P = %3d (N = %2d), u = %.1f, J_typ = %5.2f: square freq: %+.4f (= %+.3f W^2/N); non-square: %+.4f (= %+.3f W^2/N); total %+.4f (= %+.3f W^2/N)' % (P, N, u, P ** (1 - u / 2), sq / Den, sq / Den / (W2 / N), ns / Den, ns / Den / (W2 / N), (sq + ns) / Den, (sq + ns) / Den / (W2 / N)), flush=True)
