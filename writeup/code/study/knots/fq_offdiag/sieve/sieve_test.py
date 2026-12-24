import sys, itertools
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics, pmul
q = 3
irr = {k: irreducibles(k, q) for k in range(1, 10)}
gcache = {}
def G(D):
    if D not in gcache: gcache[D] = [g for d in range(1, D + 1) for g in squarefree_monics(d, q)]
    return gcache[D]
for n, m, lim in [(2,4,99), (2,6,99), (3,9,40), (4,8,40), (1,5,99), (2,2,99), (3,3,99), (1,3,99)]:
    D = (n + m) // 2; gs = G(D); tot = bad = 0
    A = irr[n][:lim]; B = irr[m][:lim]
    for f in A:
        for f2 in B:
            if f == f2: continue
            tot += 1; s = 1 + sum(jacobi(pmul(f, f2, q), g, q) for g in gs); bad += (s != 0)
    print('(%d,%d) D=%d: pairs %d nonzero %d -> %s' % (n, m, D, tot, bad, 'PASS' if bad == 0 else 'FAIL'), flush=True)
