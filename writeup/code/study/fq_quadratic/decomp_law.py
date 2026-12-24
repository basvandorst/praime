"""Decomposition of (s_n - s_1)^2 into Sp(4) characters V_{a,b} (a+b <= 2n), coefficients in Q[q], for several n: the law of Result J.
Uses sp4_chars*.pkl (whichever covers 2n)."""
import sys, pickle, sympy as sp
A1, A2, Q = sp.symbols('a1 a2 q')
n = int(sys.argv[1]); pk = sys.argv[2] if len(sys.argv) > 2 else 'sp4_chars.pkl'
polys = {k: sp.sympify(v) for k, v in pickle.load(open(pk, 'rb')).items() if k[0] + k[1] <= 2 * n}
def power_sums_sym(top):
    e = [1, -A1, A2, -Q * A1, Q * Q]; s = {1: e[1]}
    s[2] = e[1] * s[1] - 2 * e[2]; s[3] = e[1] * s[2] - e[2] * s[1] + 3 * e[3]; s[4] = e[1] * s[3] - e[2] * s[2] + e[3] * s[1] - 4 * e[4]
    for k in range(5, top + 1): s[k] = e[1] * s[k - 1] - e[2] * s[k - 2] + e[3] * s[k - 3] - e[4] * s[k - 4]
    return {k: sp.expand(v) for k, v in s.items()}
s = power_sums_sym(n); target = sp.expand((s[n] - s[1])**2)
keys = [k for k in polys if (k[0] + k[1]) % 2 == 0]
unk = []; expr = 0
for k in keys:
    for j in range(0, n + 1):
        u = sp.Symbol('u_%d_%d_%d' % (k[0], k[1], j)); unk.append(u); expr += u * Q**j * polys[k]
eqs = sp.Poly(sp.expand(expr - target), A1, A2, Q).coeffs()
sol = list(sp.linsolve(eqs, unk))[0]
cmap = {}
for u, val in zip(unk, sol):
    _, a, b, j = u.name.split('_'); a, b, j = int(a), int(b), int(j)
    if val != 0: cmap[(a, b)] = cmap.get((a, b), 0) + val * Q**j
print('n = %d:' % n, '; '.join('c_%d,%d = %s' % (k[0], k[1], sp.factor(v)) for k, v in sorted(cmap.items(), key=lambda t: (t[0][0] + t[0][1], t[0][1]))))
