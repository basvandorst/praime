# S_g(n) for all squarefree monic g of degree d <= DMAX and n in NS; saves npz per q.
import sys, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); DMAX = int(sys.argv[2]); NS = [int(x) for x in sys.argv[3].split(',')]
irr = {n: irreducibles(n, q) for n in NS}
out = {}
for d in range(1, DMAX + 1):
    gs = list(squarefree_monics(d, q)); S = np.zeros((len(NS), len(gs)), dtype=np.int64); I = np.zeros((len(NS), len(gs)), dtype=np.int64)
    for gi, g in enumerate(gs):
        for ni, n in enumerate(NS):
            v = [jacobi(f, g, q) for f in irr[n]]; S[ni, gi] = sum(v); I[ni, gi] = sum(1 for x in v if x)
    out['S%d' % d] = S; out['I%d' % d] = I; print('d=%d #g=%d done' % (d, len(gs)), flush=True)
np.savez('S_q%d.npz' % q, NS=np.array(NS), DMAX=DMAX, In=np.array([len(irr[n]) for n in NS]), **out)
