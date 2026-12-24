# Exact fourth moments of S_g(n) over squarefree monic g of degree d; cache S vectors; four-distinct-prime term Q4(n,d); sum rules.
import sys, pickle, os, itertools
from fractions import Fraction as F
sys.path.insert(0, '/home/bas/praime/writeup/code/study/fq_quadratic'); from fqvar import jacobi, irreducibles, squarefree_monics
q = int(sys.argv[1]); n = int(sys.argv[2]); ds = [int(x) for x in sys.argv[3].split(',')]
irr = irreducibles(n, q); I = len(irr)
for d in ds:
    fn = 'S_q%d_n%d_d%d.pkl' % (q, n, d)
    if os.path.exists(fn): V = pickle.load(open(fn, 'rb'))
    else:
        V = [[jacobi(f, g, q) for f in irr] for g in squarefree_monics(d, q)]; pickle.dump(V, open(fn, 'wb'))
    ng = len(V); S = [sum(v) for v in V]; D = [sum(1 for x in v if x) for v in V]
    M1 = sum(S); M2 = sum(s * s for s in S); M3 = sum(s ** 3 for s in S); M4 = sum(s ** 4 for s in S)
    # power sums of symbols per g: P2 = sum chi^2 = D, P3 = sum chi^3 = S, P4 = D.
    # S^4 = sum over ordered 4-tuples; four-distinct term Q4 = sum_g sum_{f1..f4 distinct} prod chi = via Newton on symmetric sums:
    # e4-type: number of ordered distinct 4-tuples product = S^4 - 6 S^2 D + 8 S*S + 3 D^2 - 6 D   [standard: sum_{distinct} x1x2x3x4 = p1^4 - 6 p1^2 p2 + 3 p2^2 + 8 p1 p3 - 6 p4 with p2=p4=D, p3=S]
    Q4 = sum(s ** 4 - 6 * s * s * Dg + 3 * Dg * Dg + 8 * s * s - 6 * Dg for s, Dg in zip(S, D))
    Q2 = sum(s * s - Dg for s, Dg in zip(S, D))
    m1 = F(M1, ng); m2 = F(M2, ng); m3 = F(M3, ng); m4 = F(M4, ng)
    k4 = m4 - 4 * m3 * m1 - 3 * m2 * m2 + 12 * m2 * m1 * m1 - 6 * m1 ** 4
    print('q=%d n=%d d=%d #g=%d I=%d | M1=%d M2=%d M4=%d | Q2=%d Q4=%d | kappa4=%s=%.4f | kappa4/I^2=%.5f | M4/(3 M2^2/#g)=%.4f' % (q, n, d, ng, I, M1, M2, M4, Q2, Q4, k4, float(k4), float(k4) / I ** 2, M4 / (3 * M2 * M2 / ng) if M2 else float('nan')), flush=True)
