# Off-diagonal F_q[t] pair sums Pi(n,n';d) = sum_{g sqfree monic deg d} S_g(n) S_g(n') via point counts (Theorem I), kernel units.
import sys, time, math, numpy as np
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/fq_principle')
from principle import squarefree_monics, Ext, point_sums, S_from_counts, count_irreducibles, usp_moments
from fractions import Fraction
q = int(sys.argv[1]); n, n2 = [int(x) for x in sys.argv[2].split(',')]; dlist = [int(x) for x in sys.argv[3].split(',')]
In, In2 = count_irreducibles(q, n), count_irreducibles(q, n2)
exts = {}
print('q=%d (n,n\')=(%d,%d) I_n=%d I_n\'=%d' % (q, n, n2, In, In2), flush=True)
for d in dlist:
    t0 = time.time(); G = (d - 1) // 2
    C = squarefree_monics(q, d); ng = len(C)
    if G == 0:
        Pi = 0
    else:
        ts = []
        for m in range(1, G + 1):
            if m not in exts: exts[m] = Ext(q, m)
            ts.append(point_sums(C, exts[m]))
        S1 = S_from_counts(ts, q, d, n); S2 = S_from_counts(ts, q, d, n2)
        Pi = int(sum(int(a) * int(b) for a, b in zip(S1, S2)))
    ku = Fraction(Pi * q ** ((n + n2) // 2), ng * In * In2)
    M = usp_moments(G, [1, n, n2], {1: 4000, 2: 800, 3: 160, 4: 48}.get(G, 24)) if G >= 1 else None
    haar = (ng / (n * n2)) * (q * M[(1, 1)] - q ** ((n2 + 1) // 2) * M[(1, n2)] - q ** ((n + 1) // 2) * M[(n, 1)] + q ** ((n + n2) // 2) * M[(n, n2)]) if M else 0.0
    kuh = haar * q ** ((n + n2) // 2) / (ng * In * In2)
    print('d=%d G=%d #g=%d Pi=%d ku=%s=%.5f | Haar: M11=%.3f M1n\'=%.3f Mn1=%.3f Mnn\'=%.4f -> Pi_haar=%.1f ku_haar=%.4f | %.1fs'
          % (d, G, ng, Pi, ku, float(ku), M[(1, 1)] if M else 0, M[(1, n2)] if M else 0, M[(n, 1)] if M else 0, M[(n, n2)] if M else 0, haar, kuh, time.time() - t0), flush=True)
