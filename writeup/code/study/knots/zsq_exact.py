"""Independent check of the Z-twin prediction (KNOTS 9) by EXACT enumeration at small P.
g(u) = E[S_k^2] / E[N_k] over ALL odd squarefree k with weight Phi(k/M), Phi(x) = x^4 e^{-x^2/2}, M = P^u,
S_k = sum_{p <= P, p = 1 mod 4, p not | k} (p/k) = sum (k/p) (reciprocity, p = 1 mod 4), N_k = #{p not | k}.
No Poisson, no Moebius, no sampling: a plain weighted sum over k <= 7.5 M, in segments.  Usage: zsq_exact.py P u1 u2 ...
"""
import sys, math, numpy as np
MEXP = 6 if 'm=6' in sys.argv else 4
CLS = 3 if 'c=3' in sys.argv else (0 if 'c=all' in sys.argv else 1)
sys.argv = [a for a in sys.argv if a not in ('m=6', 'c=3', 'c=all')]
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = [int(q) for q in pr[((pr % 4 == CLS) | (CLS == 0)) & (pr >= 3)]]; N = len(Q); P = Q[-1]   # p = 3 mod 4: (p/k) = (-1)^((k-1)/2) (k/p), sign drops out of S_k^2
W2N = sum(q ** -0.5 for q in Q) ** 2 / N
print('P = %d, N = %d, W^2/N = %.4f' % (P, N, W2N), flush=True)
tabs = {}
for q in Q:
    tab = np.full(q, -1, dtype=np.int8); tab[0] = 0; tab[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1; tabs[q] = tab
KMAX = int(7.5 * P ** max(us)) + 1
SEG = 4_000_000
num = {u: 0.0 for u in us}; den = {u: 0.0 for u in us}
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1)
    sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(hi**0.5) + 1):
        d2 = d * d; first = (-lo) % d2
        sq[first::d2] = False
    k = np.arange(lo, hi, dtype=np.int64)[sq]; k = k[(k % 2 == 1) & (k >= 3)]
    S = np.zeros(len(k), dtype=np.int32); Nk = np.zeros(len(k), dtype=np.int32)
    ksign = np.where(k % 4 == 3, -1, 1).astype(np.int8)   # reciprocity: (p/k) = (k/p) unless p = k = 3 mod 4
    for q in Q:
        v = tabs[q][k % q]
        if CLS == 0 and q % 4 == 3: v = v * ksign
        S += v; Nk += (v != 0)
    Psi = S.astype(np.float64) ** 2 - Nk
    kf = k.astype(np.float64)
    for u in us:
        x = kf / P ** u; w = np.where(x < 7.5, x**MEXP * np.exp(-x * x / 2), 0.0)
        num[u] += float((w * Psi).sum()); den[u] += float((w * Nk).sum())
    print('  segment to %d done' % hi, flush=True)
print('%5s %10s %10s %8s' % ('u', 'g_exact', 'kernel', 'J=P^(1-u/2)'))
for u in us:
    g = 1 + num[u] / den[u]
    print('%5.2f %10.4f %10.3f %8.2f' % (u, g, (1 - g) / W2N, P ** (1 - u / 2)), flush=True)
