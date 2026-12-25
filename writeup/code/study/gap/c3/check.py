# Independent check: q = 2, bitmask polynomials, plain Python. Irreducibles by trial division; interval counts; next-irreducible gaps.
def pmod(a, b):
    db = b.bit_length()
    while a.bit_length() >= db: a ^= b << (a.bit_length() - db)
    return a
def irr(f):
    d = f.bit_length() - 1
    return all(pmod(f, g) != 0 for g in range(2, 1 << (d // 2 + 1)))
from lib import GA
import numpy as np
n = 12; I = [f for f in range(1 << n, 1 << (n + 1)) if irr(f)]
print("degree 12 irreducibles", len(I), "(Gauss 335)")
for m in (3, 6, 9):
    k = n - m; cnt = {}
    for f in I:
        top = (f >> k) & ((1 << m) - 1)                  # coefficients f_{n-1}..f_k, f_{n-1} highest bit
        e = sum(((top >> (m - i)) & 1) << (i - 1) for i in range(1, m + 1))
        cnt[e] = cnt.get(e, 0) + 1
    Pi = GA(2, m).pi(n)[0][n]
    print("m", m, "k", k, "intervals", 2**m, "mismatches", sum(int(Pi[e]) != cnt.get(e, 0) for e in range(2**m)))
g = np.diff(I); print("mean gap degree 12: %.2f" % g.mean())
