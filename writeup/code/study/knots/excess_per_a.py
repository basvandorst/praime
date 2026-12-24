# Per Möbius index a: direct pair sum (all odd b, squares included) vs the kernel's a-term, kernel units, P0 and u from argv.
import sys, math, numpy as np; from sympy import mobius
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('AMAX = 201')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4}; exec(body, ns); K1 = ns['K1']
P0 = int(sys.argv[1]); us = [float(x) for x in sys.argv[2:]]
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1]; N = len(Q); P = int(Q[-1]); Qf = Q.astype(float); w = Qf**-0.5
W2 = w.sum()**2 - (w * w).sum(); eps = np.where((Qf % 8 == 1) | (Qf % 8 == 7), 1.0, -1.0)
F0 = 3 * math.sqrt(2 * math.pi)
tabs = [(-np.ones(p, dtype=np.int8)) for p in Q]
for t, p in zip(tabs, Q): t[0] = 0; t[(np.arange(1, p) ** 2) % p] = 1
for u in us:
    M = P ** u; BMAX = int(7.5 * M) + 1
    b = np.arange(1, BMAX, 2); S = np.zeros(len(b)); Nb = np.zeros(len(b))
    for p, t in zip(Q, tabs):
        v = t[b % p].astype(float); S += v; Nb += (v != 0)
    R0 = S * S - Nb; Den = N * 4 / math.pi**2 * M * F0 / 2
    ww = np.outer(w, w); np.fill_diagonal(ww, 0.0); ee = np.outer(eps, eps); JD = np.sqrt(np.outer(Qf, Qf) / M)
    print('P = %d, u = %.1f: a, mu, direct term, kernel term (systematic K1 only), kernel term incl. the (2/pp)-weighted pieces  [kernel units]' % (P, u))
    td = tk = tk2 = 0.0
    for a in range(1, int(math.sqrt(BMAX)) + 2, 2):
        mu = int(mobius(a))
        if mu == 0: continue
        wa = (a * a * b / M) ** 4 * np.exp(-(a * a * b / M) ** 2 / 2)
        direct = -mu * (wa * R0).sum() / Den / (W2 / N)
        kern = (math.pi**2 / 8) * mu / a**2 * (ww * K1(a * JD.ravel()).reshape(JD.shape)).sum() / W2
        kern2 = (math.pi**2 / 8) * mu / a**2 * (ww * (K1(a * JD.ravel()).reshape(JD.shape) + ee * (K1(math.sqrt(2) * a * JD.ravel()).reshape(JD.shape) - 0.5 * K1(a * JD.ravel() / math.sqrt(2)).reshape(JD.shape)))).sum() / W2
        td += direct; tk += kern; tk2 += kern2
        if a <= 21 or abs(direct) > 0.003: print('   a = %3d  mu = %+d  direct %+.4f  kernel %+.4f  kernel+2terms %+.4f   (X = M/a^2 = %.0f, P = %d)' % (a, mu, direct, kern, kern2, M / a / a, P))
    print('   totals: direct %.4f, kernel %.4f, kernel+2terms %.4f' % (td, tk, tk2), flush=True)
