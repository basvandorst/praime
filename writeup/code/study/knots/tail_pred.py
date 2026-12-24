# Registered prediction (KNOTS 9i): Gaussian tails of S_k with variance sigma^2 = sum_p a_p - Delta2_kernel (primes 1 mod 4 <= P).
import sys, math, numpy as np; from sympy import mobius
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('exact = ')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4, 'CLS': 1, 'MIXED_MODE': 'none'}; exec(body, ns)
N, P, w2n, ks = ns['predict'](P0, us)
Q = ns['primes_1mod4'](P0).astype(float); sa = (1 - 1 / (Q + 1)).sum()
print('P = %d, N = %d, sum a_p = %.4f' % (P, N, sa))
for u, k in zip(us, ks):
    sig2 = sa - w2n * N * k
    tails = [math.erfc(t / math.sqrt(2)) for t in (1, 2, 2.5, 3)]
    print('u = %.2f: sigma^2_pred = %.3f (Delta2 = %.3f); Gaussian weighted fraction |S_k| > t sigma_pred for t = 1, 2, 2.5, 3: %.5f %.5f %.5f %.5f; also predicted E|S| = sigma sqrt(2/pi) = %.3f' % (u, sig2, w2n * N * k, *tails, math.sqrt(sig2 * 2 / math.pi)))
