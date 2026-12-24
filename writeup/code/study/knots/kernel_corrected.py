# Coded kernel  : pair term  K(J) - (1/2)(2/pp') K(sqrt2 J)
# Corrected     : pair term  K(J) + (2/pp') [K(sqrt2 J) - (1/2) K(J/sqrt2)]     (from the exact four-class split, factor2_classes.log)
# Compare both with the exact enumerations stored in zkernel_theory.py (dict 'exact', kernel units (1-g) N / W^2).
import sys, math, numpy as np; from sympy import mobius
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('def predict')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4}; exec(body, ns); K = ns['K']
exec(src[src.index('exact = '):src.index("if __name__")], ns); exact = {k: v for k, v in ns['exact'].items() if k <= 9973}
def primes1(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[(p % 4 == 1)].astype(float)
for P0, tab in exact.items():
    Q = primes1(P0); N = len(Q); P = Q[-1]; w = Q**-0.5; eps = np.where((Q % 8 == 1) | (Q % 8 == 7), 1.0, -1.0)
    W2 = w.sum()**2 - (w * w).sum(); ww = np.outer(w, w); ee = np.outer(eps, eps); np.fill_diagonal(ww, 0.0)
    print('P = %d (N = %d):   u    exact   coded   corrected   (coded-exact, corrected-exact)' % (P, N))
    for u, ex in sorted(tab.items()):
        JD = np.sqrt(np.outer(Q, Q) / P**u).ravel(); KJ = K(JD).reshape(N, N); K2 = K(math.sqrt(2) * JD).reshape(N, N); Kh = K(JD / math.sqrt(2)).reshape(N, N)
        coded = (ww * (KJ - 0.5 * ee * K2)).sum() / W2; corr = (ww * (KJ + ee * (K2 - 0.5 * Kh))).sum() / W2
        print('   %4.2f   %.3f   %.3f   %.3f   (%+.3f, %+.3f)' % (u, ex, coded, corr, coded - ex, corr - ex))
