"""Loop 2: structure of the kernel of the quadratic-character system, and the rank restricted to squarefree columns.
For q = 3, n = 4, 5, 6 and q = 5, n = 4: conductors g squarefree of degree <= n+1 (rank saturates there).
(a) kernel vectors: which f carry them (factorisation type: squarefree? square part degree).
(b) rank of the sub-matrix on squarefree f only, by D; minimal D with rank = #squarefree monics of degree n (= q^n - q^(n-1)).
(c) kernel dimension vs guesses: I_2, I_3, number of monics of degree n with a square factor, etc.
"""
import sys, numpy as np
from collections import Counter
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics
import fqvar

def is_squarefree(f, q):
    # f tuple of coefficients? use fqvar helpers if present
    return fqvar.is_squarefree(f, q) if hasattr(fqvar, 'is_squarefree') else None

for q, n in [(3, 4), (3, 5), (3, 6), (5, 4)]:
    F = list(monics(n, q)); sqf = set(squarefree_monics(n, q)); irr = set(irreducibles(n, q))
    issq = np.array([f in sqf for f in F])
    rows = []; degs = []
    for d in range(1, n + 2):
        for g in squarefree_monics(d, q):
            rows.append([jacobi(f, g, q) for f in F]); degs.append(d)
    A = np.array(rows, dtype=float); degs = np.array(degs)
    # (a) kernel
    u, s, vt = np.linalg.svd(A, full_matrices=True)
    tol = 1e-8 * s[0]; r = int((s > tol).sum()); K = vt[r:]          # kernel basis rows
    supp = np.abs(K).max(axis=0) > 1e-9
    print('q=%d n=%d: rank %d of %d, kernel dim %d; kernel support: %d columns, of which squarefree %d, non-squarefree %d (total non-squarefree columns %d)' %
          (q, n, r, len(F), len(F) - r, supp.sum(), (supp & issq).sum(), (supp & ~issq).sum(), (~issq).sum()), flush=True)
    # does the kernel vanish on squarefree columns entirely?
    print('   max |kernel| on squarefree columns: %.2e; on non-squarefree: %.2e' % (np.abs(K[:, issq]).max() if issq.any() else 0, np.abs(K[:, ~issq]).max()), flush=True)
    # (b) squarefree-restricted ranks
    out = []
    for D in range(1, n + 2):
        M = A[degs <= D][:, issq]; out.append((D, M.shape[0], np.linalg.matrix_rank(M)))
    nsq = int(issq.sum()); Dmin = next((D for D, m, rk in out if rk == nsq), None)
    print('   squarefree columns: %d; ranks by D: %s; minimal D with full rank: %s (genus (D-1)/2 = %s; sieve depth %d)' %
          (nsq, ' '.join('D=%d:%d' % (D, rk) for D, m, rk in out), Dmin, None if Dmin is None else (Dmin - 1) / 2, n // 2), flush=True)
    if Dmin is not None:
        M = A[degs <= Dmin][:, issq]; x = np.array([f in irr for f, ok in zip(F, issq) if ok], dtype=float)
        sol, *_ = np.linalg.lstsq(M, M @ x, rcond=None)
        print('   lstsq on squarefree columns recovers the irreducibles: max |sol - x| = %.1e' % np.abs(sol - x).max(), flush=True)
