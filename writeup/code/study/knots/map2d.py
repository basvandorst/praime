# Two-dimensional map of the pair term: bins of p/M and p'/M; exact E_k[S_i S_j - delta_ij P1_i] vs kernel, in kernel units of the bin pair, with s.e.
import sys, math, numpy as np; from sympy import primerange; from kern_m import build
K = build(4); P0 = int(sys.argv[1]); M = float(sys.argv[2]); edges = [float(x) for x in sys.argv[3:]]
Q = np.array([p for p in primerange(5, P0 + 1) if p % 4 == 1]); P = max(primerange(3, P0 + 1)); N = len(Q)
tabs = {int(p): (-np.ones(int(p), dtype=np.int8)) for p in Q}
for p, tt in tabs.items(): tt[0] = 0; tt[(np.arange(1, p) ** 2) % p] = 1
nb = len(edges) - 1; binof = np.digitize(Q / M, edges) - 1; ok = (binof >= 0) & (binof < nb)
KMAX = int(7.5 * M) + 1; SEG = 300_000; A = np.zeros((nb, nb)); A2 = np.zeros((nb, nb)); Den = 0.0
for lo in range(1, KMAX + 1, SEG):
    hi = min(lo + SEG, KMAX + 1); k = np.arange(lo, hi); sq = np.ones(hi - lo, dtype=bool)
    for d in range(2, int(math.isqrt(hi)) + 1): sq[(-lo) % (d * d)::d * d] = False
    k = k[sq & (k % 2 == 1)]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Sb = np.zeros((nb, len(k))); Pb = np.zeros((nb, len(k)))
    for i, p in enumerate(Q):
        if not ok[i]: continue
        v = tabs[int(p)][k % p].astype(float); Sb[binof[i]] += v; Pb[binof[i]] += (v != 0)
    Den += w.sum()
    for i in range(nb):
        for j in range(i, nb):
            T = Sb[i] * Sb[j] - (Pb[i] if i == j else 0); A[i, j] += (w * T).sum(); A2[i, j] += (w * w * T * T).sum()
print('P = %d, M = %.0f, bins of p/M: %s' % (P, M, edges))
print('%-14s %-14s %6s %10s %10s %10s %10s' % ('p/M bin', "p'/M bin", 'pairs', 'exact', 'kernel', 'rem/W2', 's.e.'))
for i in range(nb):
    for j in range(i, nb):
        qi = Q[binof == i].astype(float); qj = Q[binof == j].astype(float)
        if len(qi) == 0 or len(qj) == 0: continue
        D = np.outer(qi, qj); WW = np.ones_like(D)
        if i == j: np.fill_diagonal(D, 0.0)
        m = D > 0; Dm = D[m]; kern = -(Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum(); W2 = (Dm ** -0.5).sum()
        if i != j: pass  # ordered pairs (i, j) and (j, i): exact S_i S_j counts both; kernel over the rectangle counts once -> double it
        if i != j: kern *= 1; 
        exact = A[i, j] / Den; se = math.sqrt(A2[i, j]) / Den
        # S_i S_j for i != j = sum over p in i, p' in j of (pp'/k): one copy; for i == j: ordered pairs p != p' (both orders) -> D matrix with both orders already (full square)
        print('[%5.2f,%5.2f) [%5.2f,%5.2f) %6d %+10.3f %+10.3f %+10.4f %10.4f' % (edges[i], edges[i+1], edges[j], edges[j+1], m.sum(), exact, kern, (exact - kern) / W2, se / W2), flush=True)
