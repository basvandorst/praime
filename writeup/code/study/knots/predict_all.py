# Registered prediction of the three deficits (A^2, B^2, 2AB) at a fresh P, all odd primes, corrected prefactor (KNOTS 9g).
import sys, math, numpy as np; from sympy import mobius
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('exact = ')]
res = {}
for cls in (1, 3):
    ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4, 'CLS': cls, 'MIXED_MODE': 'none'}
    exec(body, ns)
    N, P, w2n, k = ns['predict'](P0, us); res[cls] = (N, P, w2n * N, k)
print('P = %d: N1 = %d, N3 = %d, W1^2 = %.2f, W3^2 = %.2f' % (res[1][1], res[1][0], res[3][0], res[1][2], res[3][2]))
print('   u   A^2 deficit   B^2 deficit   (absolute units = W^2 * kernel; cross deficit from mixk2.py)')
for i, u in enumerate(us): print('  %.2f   %8.2f      %8.2f' % (u, res[1][2] * res[1][3][i], res[3][2] * res[3][3][i]))
