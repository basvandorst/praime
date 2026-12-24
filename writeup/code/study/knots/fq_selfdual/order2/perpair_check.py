# Per-pair check of Theorem 2': for distinct irreducibles f, f' of degree n, sum over squarefree monic g of degree <= n of (ff'/g) = 0.
import sys; sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics, pmul
for q, n in ((3, 3), (3, 4), (3, 5), (5, 3), (5, 4), (7, 3)):
    irr = irreducibles(n, q); gs = [g for d in range(1, n + 1) for g in squarefree_monics(d, q)] + [(1,)]
    bad = 0; tot = 0
    for i, f in enumerate(irr):
        for f2 in irr[i + 1:]:
            h = pmul(f, f2, q); s = sum((jacobi(h, g, q) if len(g) > 1 else 1) for g in gs); tot += 1
            if s != 0: bad += 1
    print('q=%d n=%d: pairs %d, nonzero sums %d -> %s' % (q, n, tot, bad, 'PASS' if bad == 0 else 'FAIL'), flush=True)
