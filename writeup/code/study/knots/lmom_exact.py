# Exact first and second moments of L(1/2, chi_k) over odd squarefree k = 1 mod 4 (even primitive Kronecker characters), weight Phi(k/M).
import sys, math, numpy as np, cypari2
pari = cypari2.Pari(); pari.allocatemem(600_000_000)
M = float(sys.argv[1]); KMAX = int(7.5 * M)
k = np.arange(5, KMAX + 1, 4); sq = np.ones(len(k), dtype=bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sq[(k % (d * d)) == 0] = False
k = k[sq]; w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2)
L = np.zeros(len(k))
for i, kk in enumerate(k):
    L[i] = float(pari.lfun(pari.lfuncreate(int(kk)), 0.5))
np.savez('lmom_M%d.npz' % int(M), k=k, w=w, L=L)
m1 = (w * L).sum() / w.sum(); m2 = (w * L * L).sum() / w.sum()
print('M = %g, conductors = %d, E[L] = %.6f, E[L^2] = %.6f, Var = %.6f, min L = %.4f, frac L<0 = %.4f' % (M, len(k), m1, m2, m2 - m1 * m1, L.min(), (L < 0).mean()), flush=True)
