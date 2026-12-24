# Two-input (FE/Möbius + Haar USp) prediction only, no enumeration. Usage: predict.py q n d [d ...]
import sys, math
from principle import count_irreducibles, coprime_sqfree_count, usp_moments
q = int(sys.argv[1]); n = int(sys.argv[2])
In = count_irreducibles(q, n)
for d in [int(x) for x in sys.argv[3:]]:
    G = (d - 1) // 2
    ng = q if d == 1 else (q - 1) * q ** (d - 1)
    D = ng * In - In * coprime_sqfree_count(q, n, d - n)
    if G >= 1:
        M = usp_moments(G, [1, n], {1: 4000, 2: 800, 3: 160, 4: 48}[G]); Mnn, Mn1, M11 = M[(n, n)], M[(n, 1)], M[(1, 1)]
    else: Mnn = Mn1 = M11 = 0.0
    pred_S2 = ng / n ** 2 * (q ** n * Mnn - 2 * q ** ((n + 1) // 2) * Mn1 + q * M11)
    Pi_pred = pred_S2 - D; ku = q ** n / (ng * In * (In - 1))
    print('q=%d n=%d d=%d G=%d #g=%d I_n=%d D=%d | Haar Mnn=%.4f Mn1=%.4f M11=%.4f | pred sumS2=%.1f Pi_pred=%.1f ku_pred=%.5f | ku unit = %.6g' % (q, n, d, G, ng, In, D, Mnn, Mn1, M11, pred_S2, Pi_pred, Pi_pred * ku, 1 / ku))
