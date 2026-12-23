"""Extremality test (q = 3, n = 5): is the set S* of irreducibles of degree n a local minimiser of the small-conductor energy
E_D(S) = sum_{g squarefree monic, 1 <= deg g <= D} S_g(S)^2,  S_g = sum_{f in S} chi_g(f), over sets S of monic degree-n polynomials with |S| = |S*|?
Also the version with ALL monic g (not only squarefree) and with the normalised energy sum_g S_g^2 / (number of g of that degree).
Reports: E(S*), min over all single swaps (and how many swaps lower E), the value for random sets (mean, min of 2000), and the global minimum
of the relaxed problem (smallest eigen-direction) for scale.  Then runs a greedy descent from S* with swaps to see where it ends (overlap).
"""
import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics
q, n = 3, 5
D = int(sys.argv[1]) if len(sys.argv) > 1 else 4
F = list(monics(n, q)); irr = set(irreducibles(n, q)); xstar = np.array([f in irr for f in F], dtype=np.int64); m = int(xstar.sum())
rng = np.random.default_rng(3)

def gram(gs, weight):
    G = np.zeros((len(F), len(F)))
    for g in gs:
        row = np.array([jacobi(f, g, q) for f in F], dtype=float)
        G += weight * np.outer(row, row)
    return G

for label, Gfun in [('squarefree g, deg 1..%d, unit weight' % D, lambda: sum(gram(list(squarefree_monics(d, q)), 1.0) for d in range(1, D + 1))),
                    ('squarefree g, deg 1..%d, weight 1/#deg' % D, lambda: sum(gram(list(squarefree_monics(d, q)), 1.0 / len(list(squarefree_monics(d, q)))) for d in range(1, D + 1))),
                    ('all monic g, deg 1..%d, unit weight' % D, lambda: sum(gram(list(monics(d, q)), 1.0) for d in range(1, D + 1)))]:
    G = Gfun()
    E = lambda x: float(x @ G @ x)
    e0 = E(xstar)
    ins = np.nonzero(xstar)[0]; outs = np.nonzero(1 - xstar)[0]
    Gx = G @ xstar
    best = e0; lower = 0
    for i in ins:
        for o in outs:
            # E(x - e_i + e_o) = e0 - 2Gx_i + 2Gx_o + G_ii + G_oo - 2G_io
            e = e0 - 2 * Gx[i] + 2 * Gx[o] + G[i, i] + G[o, o] - 2 * G[i, o]
            if e < e0 - 1e-9: lower += 1
            best = min(best, e)
    rs = []
    for _ in range(2000):
        x = np.zeros(len(F)); x[rng.choice(len(F), m, replace=False)] = 1; rs.append(E(x))
    rs = np.array(rs)
    # greedy descent from S*
    x = xstar.copy().astype(float); cur = e0
    for it in range(500):
        Gx = G @ x; ins = np.nonzero(x)[0]; outs = np.nonzero(1 - x)[0]
        cand = [(cur - 2 * Gx[i] + 2 * Gx[o] + G[i, i] + G[o, o] - 2 * G[i, o], i, o) for i in ins for o in outs]
        e, i, o = min(cand)
        if e >= cur - 1e-9: break
        x[i] = 0; x[o] = 1; cur = e
    ov = int((x * xstar).sum())
    print('%-45s E(S*) = %12.2f | best single swap %12.2f (%d of %d swaps lower E) | random: mean %12.2f min %12.2f sd %10.2f | greedy from S*: E %12.2f after %d swaps, overlap %d/%d' %
          (label, e0, best, lower, len(np.nonzero(xstar)[0]) * len(np.nonzero(1 - xstar)[0]), rs.mean(), rs.min(), rs.std(), cur, it, ov, m), flush=True)
    # z-score of S* among random sets
    print('   S* z-score vs random sets: %.1f' % ((e0 - rs.mean()) / rs.std()))
