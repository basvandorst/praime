# Closed form test for the dual side: S_j(lambda)/q^{n-j} = sum over monic annihilators a (deg j) of psi(ell(a)),
# ell(a) = sum_{r<j} lam_full[n-j+r] a_r = -(next term predicted by a).  Hypothesis: with L = linear complexity of the
# padded sequence lam_full (length n), the value is q^{j-L} psi(-nxt) if L <= j and j + L < n (unique continuation nxt),
# and 0 otherwise (L > j: no annihilator; j + L >= n: ell non-constant on the affine annihilator space).
import numpy as np, itertools, collections
from core import *

def bm_next(seq, q):
    """unique next term of seq (length N) when 2L <= N... we compute via minimal connection polynomial from BM."""
    N = len(seq); C = [1]; Bp = [1]; L = 0; mm = 1; bb = 1
    for i in range(N):
        d = seq[i]
        for t in range(1, L + 1):
            if t < len(C): d = (d + C[t] * seq[i - t]) % q
        d %= q
        if d == 0: mm += 1
        elif 2 * L <= i:
            T = C[:]; coef = (d * pow(bb, q - 2, q)) % q
            C = C + [0] * max(0, len(Bp) + mm - len(C))
            for t in range(len(Bp)): C[t + mm] = (C[t + mm] - coef * Bp[t]) % q
            L = i + 1 - L; Bp = T; bb = d; mm = 1
        else:
            coef = (d * pow(bb, q - 2, q)) % q
            C = C + [0] * max(0, len(Bp) + mm - len(C))
            for t in range(len(Bp)): C[t + mm] = (C[t + mm] - coef * Bp[t]) % q
            mm += 1
    nxt = 0
    for t in range(1, L + 1):
        if t < len(C): nxt = (nxt - C[t] * seq[N - t]) % q
    return L, nxt

if __name__ == "__main__":
    tot = 0; bad = 0
    for (q, n, m, j) in [(3, 7, 5, 3), (3, 7, 5, 4), (3, 8, 6, 4), (3, 8, 6, 3), (3, 9, 7, 4), (3, 9, 7, 5), (5, 6, 4, 3), (5, 7, 5, 3), (5, 7, 5, 4), (3, 10, 8, 5), (3, 10, 8, 4)]:
        w = np.exp(2j * np.pi / q); cases = collections.Counter()
        for lam in itertools.product(range(q), repeat=m):
            S, cnt = annihilator_charsum(q, n, m, j, lam)
            lam_full = [0] * n
            for idx, i in enumerate(range(n - 1, n - m - 1, -1)): lam_full[i] = lam[idx]
            L, nxt = bm_next(lam_full, q)
            if L <= j and j + L < n: pred = q ** (j - L) * w ** ((-nxt) % q)
            else: pred = 0
            tot += 1
            if abs(S - pred) > 1e-6:
                bad += 1; cases[("L", L, "j", j, "n", n, "cnt", cnt, "S", complex(round(S.real, 3), round(S.imag, 3)))] += 1
        print("q n m j", q, n, m, j, "mismatches so far", bad, "of", tot, dict(list(cases.items())[:4]))
    print("TOTAL", bad, "mismatches of", tot)
