"""Loop 3: sieve-depth control of the crossover profile.  q = 3, n = 5 and n = 6.
Sets S_k = monic f of degree n with no irreducible factor of degree <= k (k = 0: all monics; k = floor(n/2): the irreducibles).
Per conductor degree d (squarefree g, 1 <= d <= 2n-1): ratio R_k(d) = E_d(S_k) / E_d(random subset of size |S_k|), with the exact
without-replacement baseline (mean term included).  Prediction, written before the run: R_k(d) moves monotonically in k from 1 (k = 0, exact:
S_0 is the whole population, so E_d(S_0) = (sum_f chi_g(f))^2 = 0 for d > n, ratio 0 there!) to the irreducible profile; the "rougher than random"
excess at genus 1-2 should already appear at k = 1.
Also prints E_d(S_k)/#g/|S_k| (the normalised variance) so the W-type deficit at d = 2n-1 can be read off per k.
"""
import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics
import fqvar
q = 3

def has_small_factor(f, k, irr_small):
    # irr_small: list of irreducibles of degree <= k; divisibility via fqvar.polymod if present, else via jacobi == 0 (chi_g(f) = 0 iff g | f for g irreducible)
    for g in irr_small:
        if jacobi(f, g, q) == 0: return True
    return False

for n, D in [(5, 9), (6, 11)]:
    F = list(monics(n, q)); N0 = len(F)
    irr_by_deg = {d: list(irreducibles(d, q)) for d in range(1, n // 2 + 1)}
    sets = {}
    for k in range(0, n // 2 + 1):
        small = [g for d in range(1, k + 1) for g in irr_by_deg[d]]
        sets[k] = np.array([not has_small_factor(f, k, small) for f in F], dtype=float)
    print('n = %d: sizes |S_k| = %s (irreducibles: %d)' % (n, {k: int(v.sum()) for k, v in sets.items()}, len(list(irreducibles(n, q)))), flush=True)
    header = '  %3s %7s ' % ('d', '#g') + ' '.join('R_k=%d' % k for k in sets) + '   | ' + ' '.join('V_k=%d' % k for k in sets)
    print(header, flush=True)
    for d in range(1, D + 1):
        gs = list(squarefree_monics(d, q))
        es = {k: 0.0 for k in sets}; er = {k: 0.0 for k in sets}
        for g in gs:
            row = np.array([jacobi(f, g, q) for f in F], dtype=float); tot = row.sum(); tot2 = (row ** 2).sum()
            for k, x in sets.items():
                m = x.sum(); S = row @ x; es[k] += S * S
                er[k] += m * (N0 - m) / (N0 - 1) * (tot2 - tot * tot / N0) / N0 + (m / N0) ** 2 * tot * tot
        print('  %3d %7d ' % (d, len(gs)) + ' '.join('%7.3f' % (es[k] / er[k] if er[k] > 0 else float('nan')) for k in sets) +
              '   | ' + ' '.join('%7.3f' % (es[k] / len(gs) / sets[k].sum()) for k in sets), flush=True)
