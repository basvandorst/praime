"""Regularity crossover: per conductor degree d, ratio R(d) = E_d(S*) / E[E_d(random S of the same size)], E_d(S) = sum_{g sqfree monic deg d} S_g(S)^2.
For a uniformly random m-subset of the N0 = q^n monics: E[S_g^2] = m(N0 - m)/(N0 - 1) * (sum_f chi_g(f)^2 - (sum_f chi_g(f))^2/N0)/N0 + (m/N0)^2 (sum_f chi_g(f))^2  (exact, sampling without replacement).
q = 3, n = 5 (and n = 4, 6 for the shape in d - n); d = 1..D.
"""
import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics
q = 3
for n, D in [(4, 8), (5, 9), (6, 9)]:
    F = list(monics(n, q)); irr = set(irreducibles(n, q)); x = np.array([f in irr for f in F], dtype=float); m = x.sum(); N0 = len(F)
    print('n = %d: %d monics, %d irreducibles; finite-population value m(N0-m)/(N0-1) = %.4f; N V\'(2n-1) = %.4f' % (n, N0, int(m), m*(N0-m)/(N0-1), m*(1-(m-1)/(N0-1))))
    print('  %3s %8s %14s %14s %8s' % ('d', '#g', 'E_d(S*)/#g', 'E_d(rand)/#g', 'ratio'))
    for d in range(1, D + 1):
        gs = list(squarefree_monics(d, q)); es = 0.0; er = 0.0
        for g in gs:
            row = np.array([jacobi(f, g, q) for f in F], dtype=float)
            S = row @ x; tot = row.sum(); tot2 = (row ** 2).sum()
            es += S * S
            er += m * (N0 - m) / (N0 - 1) * (tot2 - tot * tot / N0) / N0 + (m / N0) ** 2 * tot * tot
        print('  %3d %8d %14.3f %14.3f %8.3f' % (d, len(gs), es / len(gs), er / len(gs), es / er), flush=True)
