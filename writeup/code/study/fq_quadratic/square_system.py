"""Square character system: rows = squarefree monic conductors g with 1 <= deg g <= D, columns = monic f of degree n, entry chi_g(f) = (f/g) Jacobi.
Number of squarefree monic g of degree <= n is q^n (sum_{d<=n} (q^d - q^{d-1}) + q = q^n), so D = n gives a square q^n x q^n matrix.
Questions: (1) rank of the system for D = n (is the indicator of irreducibles the unique real solution?); (2) minimal D with full rank q^n;
(3) the genus needed: (D-1)/2, versus the sieve depth floor(n/2).  Over q = 3 (n = 3..6) and q = 5 (n = 3, 4).
Also: the RHS t_g = sum_{f irreducible deg n} chi_g(f) and a check that solving the system (least squares) returns the 0/1 indicator exactly.
"""
import sys, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics, squarefree_monics

for q, ns in [(3, [3, 4, 5, 6]), (5, [3, 4])]:
    for n in ns:
        F = list(monics(n, q)); irr = set(irreducibles(n, q)); x = np.array([f in irr for f in F], dtype=float)
        rows = []; degs = []
        for d in range(1, n + 2):
            for g in squarefree_monics(d, q):
                rows.append([jacobi(f, g, q) for f in F]); degs.append(d)
        A = np.array(rows, dtype=float); degs = np.array(degs)
        out = []
        for D in range(1, n + 2):
            M = A[degs <= D]; r = np.linalg.matrix_rank(M); out.append((D, M.shape[0], r))
        Dmin = next((D for D, m, r in out if r == len(F)), None)
        line = 'q=%d n=%d (%d monics, %d irreducibles): ' % (q, n, len(F), int(x.sum())) + '  '.join('D=%d:#g=%d,rank=%d' % o for o in out)
        print(line, flush=True)
        if Dmin is not None:
            M = A[degs <= Dmin]; b = M @ x
            sol, *_ = np.linalg.lstsq(M, b, rcond=None)
            print('   minimal D with full rank: %d  (genus needed (D-1)/2 = %.1f, sieve depth floor(n/2) = %d); lstsq recovers indicator: max |sol - x| = %.1e' %
                  (Dmin, (Dmin - 1) / 2, n // 2, np.abs(sol - x).max()), flush=True)
        else:
            print('   no full rank up to D = n+1', flush=True)
