import numpy as np, sys
from fractions import Fraction
q = int(sys.argv[1]); z = np.load('S_q%d.npz' % q); NS = list(z['NS']); DMAX = int(z['DMAX']); In = dict(zip(NS, z['In']))
print('q =', q, 'I_n =', In)
# raw pair sums Pi(n,n';d) = sum_g S_n(g) S_n'(g) - delta * I_n(g)  (I_n(g) = #irreducibles coprime to g)
for a in NS:
    for b in NS:
        if b < a: continue
        row = []
        for d in range(1, DMAX + 1):
            S = z['S%d' % d]; I = z['I%d' % d]; ia, ib = NS.index(a), NS.index(b)
            P = int((S[ia] * S[ib]).sum()) - (int(I[ia].sum()) if a == b else 0)
            # kernel units: divide by #g * I_a*I_b (ordered pairs f != f' ~ I_a I_b for a != b), times q^(a+b)/2 ... keep both raw and k.u.
            ng = S.shape[1]; ku = P * q ** ((a + b) / 2) / (ng * In[a] * In[b]) if a != b else P * q ** a / (ng * In[a] * (In[a] - 1))
            row.append((P, ku))
        print('n,n\'=%d,%d  raw:' % (a, b), [r[0] for r in row]); print('        ku :', ' '.join('%8.4f' % r[1] for r in row))
        # sum rule over d <= ? : cumulative sums of raw (including d = 0 term: I_a I_b or I^2 - I)
        d0 = In[a] * In[b] if a != b else In[a] * (In[a] - 1)
        cs = np.cumsum([d0] + [r[0] for r in row]); print('        cum:', list(cs))
