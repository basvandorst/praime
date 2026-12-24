# Registered prediction (KNOTS 9l): variance over odd squarefree k (weight Phi(k/M)) of the log-L proxy T_k = sum_{p = 1 mod 4, p <= P} (p/k) p^{-1/2}.
# Prediction: Var = sum_p a_p / p - sum_{p != p'} (pp')^{-1} [K(J) - (1/2)(2/pp') K(sqrt2 J)], J = sqrt(pp'/M), a_p = 1 - 1/(p+1)  (kernel normalisation as verified in 9b-9i).
import sys, math, numpy as np; from sympy import mobius
P0 = int(sys.argv[1]); us = [float(a) for a in sys.argv[2:]]
src = open('zkernel_theory.py').read(); body = src[src.index('# ---- F and its Fourier transform'):src.index('def predict')]
ns = {'sys': sys, 'math': math, 'np': np, 'mobius': mobius, 'MEXP': 4}; exec(body, ns); K = ns['K']
s = np.ones(P0 + 1, dtype=bool); s[:2] = False
for i in range(2, int(P0**0.5) + 1):
    if s[i]: s[i*i::i] = False
Q = np.nonzero(s)[0]; Q = Q[Q % 4 == 1].astype(float); N = len(Q); P = Q[-1]
w = 1 / Q; a = 1 - 1 / (Q + 1); eps = np.where((Q % 8 == 1) | (Q % 8 == 7), 1.0, -1.0)
diag = (a / Q).sum()
print('P = %d, N = %d, diagonal sum_p a_p/p = %.5f' % (P, N, diag))
for u in us:
    M = P ** u; JD = np.sqrt(np.outer(Q, Q) / M)
    T = np.outer(w, w) * (K(JD.ravel()).reshape(JD.shape) - 0.5 * np.outer(eps, eps) * K(math.sqrt(2) * JD.ravel()).reshape(JD.shape)); np.fill_diagonal(T, 0.0)
    print('u = %.2f: pair term = %.5f; Var_pred = %.5f; Var_pred / diag = %.5f' % (u, T.sum(), diag - T.sum(), (diag - T.sum()) / diag), flush=True)
