"""Determinacy test in F_q[t]: do the conductor moments M_{k,d}(S) = sum_{g sqfree monic, deg d} S_g(S)^k, S_g(S) = sum_{f in S} chi_g(f),
for k in KS and d in DS, determine the set S* of irreducibles of degree n among the monic polynomials of degree n?
Method: simulated annealing over |S| = |S*| subsets minimising the squared relative mismatch of all moments; many random starts;
report final mismatch, whether S == S*, and the overlap |S & S*|.  Also report for how many starts an exact match with S != S* was found.
q = 3, n = 5 (243 monics, 48 irreducibles).  Conductors: all squarefree monic g of degree in DS (d = 6: 486, d = 7: 1458, d = 8: 4374).
Jacobi matrix J[g, f] precomputed with fqvar.jacobi.
"""
import sys, math, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics

def build(q, n, DS):
    F = list(monics(n, q)); irr = set(irreducibles(n, q))
    xstar = np.array([f in irr for f in F]);
    G = []; dlab = []
    for d in DS:
        gs = list(squarefree_monics(d, q)); G += gs; dlab += [d] * len(gs)
    J = np.empty((len(G), len(F)), dtype=np.int8)
    for i, g in enumerate(G):
        for j, f in enumerate(F): J[i, j] = jacobi(f, g, q)
    return F, xstar, np.array(dlab), J

def moments(S, dlab, DS, KS):
    out = []
    for d in DS:
        Sd = S[dlab == d]
        for k in KS: out.append(float((Sd.astype(np.float64) ** k).sum()))
    return np.array(out)

def anneal(J, dlab, DS, KS, target, scale, m, rng, steps=200000, T0=2.0, T1=0.002):
    nF = J.shape[1]
    idx = rng.permutation(nF); inset = np.zeros(nF, dtype=bool); inset[idx[:m]] = True
    S = J[:, inset].sum(axis=1).astype(np.int64)
    def cost(S): return float((((moments(S, dlab, DS, KS) - target) / scale) ** 2).sum())
    c = cost(S); best = (c, inset.copy())
    ins = list(np.nonzero(inset)[0]); outs = list(np.nonzero(~inset)[0])
    for t in range(steps):
        T = T0 * (T1 / T0) ** (t / steps)
        i = rng.integers(len(ins)); o = rng.integers(len(outs))
        fi, fo = ins[i], outs[o]
        S2 = S - J[:, fi] + J[:, fo]
        c2 = cost(S2)
        if c2 <= c or rng.random() < math.exp((c - c2) / T):
            S = S2; c = c2; ins[i], outs[o] = fo, fi
            if c < best[0]:
                inset2 = np.zeros(nF, dtype=bool); inset2[ins] = True; best = (c, inset2)
            if c == 0: break
    return best

if __name__ == '__main__':
    q, n = 3, 5
    DS = [int(a) for a in sys.argv[1].split(',')] if len(sys.argv) > 1 else [6, 7]
    KS = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [2, 3, 4]
    nstart = int(sys.argv[3]) if len(sys.argv) > 3 else 20
    F, xstar, dlab, J = build(q, n, DS)
    m = int(xstar.sum()); print('q=%d n=%d: %d monics, %d irreducibles, %d conductors of degrees %s, moments k in %s' % (q, n, len(F), m, len(dlab), DS, KS), flush=True)
    Sstar = J[:, xstar].sum(axis=1).astype(np.int64)
    target = moments(Sstar, dlab, DS, KS); scale = np.abs(target) + 1.0
    print('target moments:', [int(x) for x in target], flush=True)
    rng = np.random.default_rng(1)
    exact_other = 0; exact_star = 0
    for s in range(nstart):
        c, inset = anneal(J, dlab, DS, KS, target, scale, m, rng)
        same = bool((inset == xstar).all()); ov = int((inset & xstar).sum())
        if c == 0 and same: exact_star += 1
        if c == 0 and not same: exact_other += 1
        print('start %2d: final mismatch %.3e  S == S*: %s  overlap %d/%d' % (s, c, same, ov, m), flush=True)
    print('exact matches: S* found %d times, other sets with identical moments %d times, out of %d starts' % (exact_star, exact_other, nstart))
