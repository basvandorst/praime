"""Exact split of S_k^2 = A^2 + B^2 + 2AB (A: primes 1 mod 4, B: primes 3 mod 4, Jacobi (p/k)) over odd squarefree k, weight Phi(k/M)."""
import sys, math, numpy as np
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]  # was: P0 = 2000; us = [float(a) for a in sys.argv[1:]] or [1.3, 1.5, 1.7]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = [int(q) for q in pr[pr >= 3]]; N = len(Q); P = Q[-1]
W1 = sum(q**-0.5 for q in Q if q % 4 == 1); W3 = sum(q**-0.5 for q in Q if q % 4 == 3)
print('P = %d, N = %d, W1^2 = %.2f, W3^2 = %.2f, 2 W1 W3 = %.2f' % (P, N, W1**2, W3**2, 2 * W1 * W3))
tabs = {}
for q in Q:
    t = np.full(q, -1, dtype=np.int8); t[0] = 0; t[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1; tabs[q] = t
KMAX = int(7.5 * P ** max(us)) + 1; SEG = 4_000_000
acc = {u: np.zeros(4) for u in us}
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(hi**0.5) + 1):
        d2 = d * d; sq[(-lo) % d2::d2] = False
    k = np.arange(lo, hi, dtype=np.int64)[sq]; k = k[(k % 2 == 1) & (k >= 3)]
    A = np.zeros(len(k), dtype=np.int32); B = np.zeros(len(k), dtype=np.int32); Nk = np.zeros(len(k), dtype=np.int32)
    ksign = np.where(k % 4 == 3, -1, 1).astype(np.int8)
    for q in Q:
        v = tabs[q][k % q]
        if q % 4 == 1: A += v
        else: B += v * ksign
        Nk += (v != 0)
    kf = k.astype(float)
    for u in us:
        x = kf / P ** u; w = np.where(x < 7.5, x**4 * np.exp(-x * x / 2), 0.0)
        acc[u] += [float((w * A.astype(float)**2).sum()), float((w * B.astype(float)**2).sum()), float((w * 2.0 * A * B).sum()), float((w * Nk).sum())]
print('%5s %10s %10s %10s | deficits (N - E[.]) in absolute units: A^2 vs W1^2, B^2 vs W3^2, 2AB vs 2 W1 W3' % ('u', 'E[A^2]/EN', 'E[B^2]/EN', 'E[2AB]/EN'))
N1 = sum(1 for q in Q if q % 4 == 1); N3 = N - N1
for u in us:
    a2, b2, ab, en = acc[u]; en /= 1
    print('%5.2f %10.4f %10.4f %+10.4f |  %6.1f  %6.1f  %6.1f' % (u, a2 / en, b2 / en, ab / en, N1 * (1 - a2 / en / (N1 / N)) if False else (N1 - a2 / en * N), (N3 - b2 / en * N), -ab / en * N))
