# per-pair sum rule: for distinct irreducibles f (deg n), f' (deg n'), n+n' even:
#   sum over squarefree monic g with deg g <= (n+n')/2 of (f f'/g) == 0   (deg 0: g = 1 contributes 1)
# and parity identity: S_n(g') = (-1)^{n d} S_n(g), g'(t) = (-1)^d g(-t) (q = 3) / scaling t -> c t (general odd q)
import sys
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics, pmul
q = int(sys.argv[1]); pairs = [tuple(int(x) for x in p.split(',')) for p in sys.argv[2:]]
for n, m in pairs:
    D = (n + m) // 2; gs = [g for d in range(1, D + 1) for g in squarefree_monics(d, q)]
    A, B = irreducibles(n, q), irreducibles(m, q); bad = 0; tot = 0
    for f in A:
        for f2 in B:
            if f == f2: continue
            ff = pmul(f, f2, q); s = 1 + sum(jacobi(ff, g, q) for g in gs); tot += 1
            if s != 0: bad += 1
    print('q=%d (n,n\')=(%d,%d): pairs %d, nonzero sums %d' % (q, n, m, tot, bad))
