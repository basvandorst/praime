"""Lane C: lean version of legendre_scaling.py for larger N (row-wise, float32 matrix product).
FROZEN before the N = 4800 run: deficit * lnP in [0.93, 1.07] (empirical 1/lnP law of N = 600..2400:
1.044, 0.997, 1.002); profile in u within 0.03 of the N = 2400 values at u = 1.5..1.9 (0.828, 0.859, 0.894, 0.930, 0.949).
"""
import sys, math, numpy as np
from sympy import primerange

def primes_1mod4(N):
    out = []
    for p in primerange(5, 10**9):
        if p % 4 == 1:
            out.append(p)
            if len(out) == N: break
    return np.array(out, dtype=np.int64)

def leg_sym(a):
    n = len(a); M = np.zeros((n, n), dtype=np.int8)
    for j in range(n):
        q = int(a[j]); e = (q - 1) // 2
        for i in range(j):
            M[i, j] = 1 if pow(int(a[i]) % q, e, q) == 1 else -1
    return M + M.T

def main(N):
    P = primes_1mod4(N); L = leg_sym(P).astype(np.float32)
    lp = np.log(P.astype(float)); lnP = lp[-1]
    edges = np.arange(0.6, 2.01, 0.1); nb = len(edges) - 1
    sums = np.zeros(nb); cnt = np.zeros(nb); tot = 0.0; totn = 0
    s = L.sum(axis=1).astype(float)
    for j0 in range(0, N, 400):
        j1 = min(N, j0 + 400)
        M2 = (L[j0:j1] @ L).astype(float)         # rows j0..j1 of L^2
        for r, j in enumerate(range(j0, j1)):
            row = M2[r]**2 / (N - 2); row[j] = np.nan
            u = (lp[j] + lp) / lnP
            b = np.clip(((u - edges[0]) / 0.1).astype(int), 0, nb - 1)
            ok = ~np.isnan(row)
            np.add.at(sums, b[ok], row[ok]); np.add.at(cnt, b[ok], 1)
            tot += row[ok].sum(); totn += ok.sum()
    mean = tot / totn
    print('N = %d, P = %d, lnP = %.3f, mean M^2/(N-2) = %.4f, deficit*lnP = %.3f' % (N, P[-1], lnP, mean, (1 - mean) * lnP))
    print('row sums: mean s = %.3f, mean s^2/(N-1) = %.4f' % (s.mean(), (s**2).mean() / (N - 1)))
    print('%6s %10s %10s' % ('u_lo', 'pairs', 'mean'))
    prof = {}
    for b in range(nb):
        if cnt[b] > 0:
            prof[round(edges[b], 1)] = sums[b] / cnt[b]
            print('%6.1f %10d %10.4f' % (edges[b], cnt[b], sums[b] / cnt[b]))
    d = (1 - mean) * lnP
    ok = 0.93 <= d <= 1.07
    print(('PASS' if ok else 'FAIL') + ' deficit*lnP = %.3f in [0.93, 1.07]' % d)
    ref = {1.5: 0.828, 1.6: 0.859, 1.7: 0.894, 1.8: 0.930, 1.9: 0.949}
    ok2 = all(abs(prof[k] - v) < 0.03 for k, v in ref.items())
    print(('PASS' if ok2 else 'FAIL') + ' profile within 0.03 of N = 2400 at u = 1.5..1.9')

if __name__ == '__main__':
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 4800)
