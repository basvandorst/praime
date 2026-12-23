"""Local determinacy of the irreducibles by conductor moments (q = 3, n = 5).
x in R^243 = membership weights of monic degree-n polynomials; S_g(x) = sum_f x_f chi_g(f) = (J x)_g.
Moment map  m(x) = ( sum_{g: deg g = d} S_g(x)^k )_{d in DS, k in KS}.
(1) Jacobian rank at x* (indicator of the irreducibles): dm_{d,k}/dx_f = k sum_g S_g^{k-1} J[g,f].  Full rank 243 => x* is locally the unique
    real weighting with these moments (inverse function theorem).  Also rank restricted to tangent directions of the simplex sum x_f = |S*|.
(2) Exact swaps: for every single swap (f_in -> f_out) and every double swap, does the full moment vector stay the same?  Exact integer check.
(3) Same with only k = 2 (variances) and only d = 2n-1 ... to see how much of the tower is needed.
Also the rank of the second-moment Gram matrices G_d = J_d^T J_d alone (that is the quadratic form; its rank bounds what variances can see).
"""
import sys, itertools, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics

q, n = 3, 5
DS = [int(a) for a in sys.argv[1].split(',')] if len(sys.argv) > 1 else [6, 7, 8]
KS = [int(a) for a in sys.argv[2].split(',')] if len(sys.argv) > 2 else [2, 3, 4]
F = list(monics(n, q)); irr = set(irreducibles(n, q)); xstar = np.array([f in irr for f in F], dtype=np.int64)
Jd = {}
for d in DS:
    gs = list(squarefree_monics(d, q)); J = np.empty((len(gs), len(F)), dtype=np.int64)
    for i, g in enumerate(gs):
        for j, f in enumerate(F): J[i, j] = jacobi(f, g, q)
    Jd[d] = J
print('q=%d n=%d: %d monics, %d irreducibles; conductors:' % (q, n, len(F), xstar.sum()), {d: Jd[d].shape[0] for d in DS}, flush=True)

def moment_vec(x, DS_, KS_):
    out = []
    for d in DS_:
        S = Jd[d] @ x
        for k in KS_: out.append(int((S ** k).sum()))
    return out

def jac(x, DS_, KS_):
    rows = []
    for d in DS_:
        S = (Jd[d] @ x).astype(np.float64)
        for k in KS_: rows.append(k * (S ** (k - 1)) @ Jd[d])
    return np.array(rows)

def report(DS_, KS_, label):
    A = jac(xstar, DS_, KS_)
    r = np.linalg.matrix_rank(A)
    # tangent to sum x = const
    Q = np.eye(len(F)) - np.ones((len(F), len(F))) / len(F)
    rt = np.linalg.matrix_rank(A @ Q)
    m0 = moment_vec(xstar, DS_, KS_)
    ins = np.nonzero(xstar)[0]; outs = np.nonzero(1 - xstar)[0]
    nsingle = 0
    for i in ins:
        for o in outs:
            x = xstar.copy(); x[i] = 0; x[o] = 1
            if moment_vec(x, DS_, KS_) == m0: nsingle += 1
    print('%-40s rows %4d  rank %3d  (tangent rank %3d of %d)  exact single swaps preserving all moments: %d of %d' %
          (label, A.shape[0], r, rt, len(F) - 1, nsingle, len(ins) * len(outs)), flush=True)
    return r

for d in DS:
    G = Jd[d].T @ Jd[d]
    print('Gram rank of J_%d^T J_%d: %d of %d' % (d, d, np.linalg.matrix_rank(G.astype(float)), len(F)))
report(DS, [2], 'k = 2 only, d in %s' % DS)
report(DS, [2, 3], 'k = 2,3, d in %s' % DS)
report(DS, KS, 'k in %s, d in %s' % (KS, DS))
for d in DS: report([d], KS, 'd = %d only, k in %s' % (d, KS))
# double swaps on the full tower, exact
m0 = moment_vec(xstar, DS, KS); ins = np.nonzero(xstar)[0]; outs = np.nonzero(1 - xstar)[0]
cnt = 0; tot = 0
Ssd = {d: Jd[d] @ xstar for d in DS}
for (i1, i2) in itertools.combinations(ins, 2):
    for (o1, o2) in itertools.combinations(outs, 2):
        tot += 1
        ok = True
        for d in DS:
            S = Ssd[d] - Jd[d][:, i1] - Jd[d][:, i2] + Jd[d][:, o1] + Jd[d][:, o2]
            for k in KS:
                if int((S ** k).sum()) != m0[(DS.index(d)) * len(KS) + KS.index(k)]: ok = False; break
            if not ok: break
        if ok: cnt += 1
    if tot > 3_000_000: break
print('double swaps preserving the full tower: %d of %d tested' % (cnt, tot))
