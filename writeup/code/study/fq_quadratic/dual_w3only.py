"""Exact V'(q; n, 2n-2) from W_0..W_3 only (identity (1): higher W do not enter at d = 2n-2).  Independent check of n7_theorem.py."""
import sys
sys.path.insert(0, '/tmp/claude-1000/s/687288074341/scratchpad/fq_quadratic')
from fqvar import irreducibles, jacobi, monics
from fractions import Fraction
q, n = int(sys.argv[1]), int(sys.argv[2])
irr = irreducibles(n, q); I = len(irr)
W = [I * (I - 1)]
for i in (1, 2, 3):
    tot = 0
    for h in monics(i, q):
        T = 0; cnt = 0
        for f in irr:
            j = jacobi(f, h, q)
            if j: T += j; cnt += 1
        tot += T * T - cnt
    W.append(tot)
off = q**(n-1) * W[0] - q**(n-2) * (W[0] + W[1]) - q**(n-2) * (W[0] + W[1] + W[2]) + q**(n-3) * sum(W)
D = I * (q**(2*n-2) - q**(2*n-3) - q**(n-2) + q**(n-3))
print('q = %d, n = %d, I = %d, W = %s,  V\'(q; n, 2n-2) = %s = %.7f' % (q, n, I, W, Fraction(D + off, D), (D + off) / D), flush=True)
