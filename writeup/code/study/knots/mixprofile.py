"""Mixed-pair correlations: for the dual character of a mixed pair (p = 1, p' = 3 mod 4), chi_{4pp'}(l) = (p/l)(p'/l) (Jacobi, l odd).
A_l = sum_{p=1(4)} (p/l) p^{-1/2}, B_l = sum_{p'=3(4)} (p'/l) p'^{-1/2};  the mixed analogue of R(l) is A_l B_l (no sigma term: p != p' automatically).
Compare the cumulative mean over odd non-square l <= X of A_l B_l with that of R(l) for the same-class pairs."""
import math, numpy as np
P0 = 2000; LMAX = 200000
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
pr = np.nonzero(s)[0]; Q = [int(q) for q in pr[pr >= 3]]
ls = np.arange(LMAX + 1); A = np.zeros(LMAX + 1); B = np.zeros(LMAX + 1); sigA = np.zeros(LMAX + 1)
lsign = np.where(ls % 4 == 3, -1, 1)
for q in Q:
    t = np.full(q, -1, dtype=np.int8); t[0] = 0; t[(np.arange(1, (q + 1) // 2) ** 2) % q] = 1
    v = t[ls % q].astype(float)              # (l/q)
    if q % 4 == 1: A += v * q**-0.5; sigA += (v != 0) / q
    else: B += v * lsign * q**-0.5           # (q/l) = (l/q) (-1)^{(l-1)/2 (q-1)/2}
odd = (ls % 2 == 1); odd[0] = False
ns = odd.copy(); ns[np.arange(1, int(math.isqrt(LMAX)) + 1) ** 2] = False
R1 = A * A - sigA
print('mean over odd non-square l <= X:   X    <A B>    <R_1>    <A>    <B>   (P = %d)' % Q[-1])
for X in (30, 100, 300, 1000, 3000, 10000, 30000, 100000, 200000):
    m = ns[:X + 1]
    print('%8d  %+8.4f  %+8.4f  %+7.3f  %+7.3f' % (X, (A * B)[:X + 1][m].mean(), R1[:X + 1][m].mean(), A[:X + 1][m].mean(), B[:X + 1][m].mean()))
