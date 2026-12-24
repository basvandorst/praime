# Multiplicities m_lambda of the irreducible characters chi_lambda of USp(2G) in (tr U^n)^2, by exact Weyl integration on a grid
# (all integrands are trigonometric polynomials; grid N exceeds the frequency range, so the DFT zero mode is exact up to rounding).
import numpy as np, itertools, sys
def alternant(th, mu):
    # A_mu(theta) = det[ e^{i mu_j th_k} - e^{-i mu_j th_k} ]_{j,k}, th shape (M, G)
    M, G = th.shape
    A = np.empty((M, G, G), dtype=complex)
    for j in range(G):
        for k in range(G):
            A[:, j, k] = np.exp(1j * mu[j] * th[:, k]) - np.exp(-1j * mu[j] * th[:, k])
    return np.linalg.det(A)
def mults(G, n, maxw, N=None):
    rho = np.arange(G, 0, -1)
    maxlam1 = maxw
    if N is None: N = 2 * n + 2 * G + maxlam1 + 8
    grid = 2 * np.pi * np.arange(N) / N
    lams = [l for l in itertools.product(range(maxw + 1), repeat=G) if all(l[i] >= l[i + 1] for i in range(G - 1)) and sum(l) <= maxw and sum(l) % 2 == 0]
    acc = {l: 0.0 + 0j for l in lams}; norm = 0.0 + 0j
    # iterate over the grid in chunks over the first coordinate
    rest = np.array(list(itertools.product(grid, repeat=G - 1))) if G > 1 else np.zeros((1, 0))
    for t0 in grid:
        th = np.hstack([np.full((rest.shape[0], 1), t0), rest])
        p = (2 * np.cos(n * th)).sum(axis=1)
        Arho = alternant(th, rho)
        w = p**2 * np.conj(Arho)
        norm += (np.abs(Arho)**2).sum()
        for l in lams:
            acc[l] += (w * alternant(th, np.array(l) + rho)).sum()
    out = {l: (acc[l] / norm).real * 1 for l in lams}   # E[p^2 chi_l] = (1/(|W| N^G)) sum p^2 A_{l+rho} conj(A_rho); norm = |W| N^G exactly
    return out
if __name__ == '__main__':
    for G in [1, 2, 3, 4]:
        for n in [2 * G + 1, 2 * G + 3, 2 * G + 5]:
            maxw = min(2 * n, 2 * G + 4) if G < 4 else 6
            m = mults(G, n, maxw)
            nz = {l: round(v) for l, v in m.items() if abs(v) > 1e-6}
            chk = max(abs(v - round(v)) for v in m.values())
            print('USp(%d) n=%2d: multiplicities of chi_lambda in (tr U^n)^2 for |lambda| <= %d (nonzero only): %s   [max rounding error %.1e]' % (2 * G, n, maxw, nz, chk), flush=True)
