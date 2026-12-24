"""Check n T_r = -(s_n - s_1) for squarefree sextics: sum_r T_r^2 (Jacobi symbols, q = 3, n = 7) vs H6_7(3)/49 from sextic_hist_3.npz."""
import sys, numpy as np
sys.path.insert(0, '.')
from fqvar import irreducibles, jacobi, monics, pgcd, deriv, deg
q, n = 3, 7
irr = irreducibles(n, q)
I = len(irr)
tot = 0; cnt = 0
for r in monics(6, q):
    if deg(pgcd(r, deriv(r, q), q)) > 0: continue
    cnt += 1
    T = sum(jacobi(f, r, q) for f in irr); tot += T * T
z = np.load('sextic_hist_3.npz')
def psums(a1, a2, top):
    e = [1, -a1, a2, -q * a1, q * q]; t = {1: e[1]}
    t[2] = e[1] * t[1] - 2 * e[2]; t[3] = e[1] * t[2] - e[2] * t[1] + 3 * e[3]; t[4] = e[1] * t[3] - e[2] * t[2] + e[3] * t[1] - 4 * e[4]
    for k in range(5, top + 1): t[k] = e[1] * t[k - 1] - e[2] * t[k - 2] + e[3] * t[k - 3] - e[4] * t[k - 4]
    return t
H6 = sum(int(w) * (psums(int(x), int(y), n)[n] - psums(int(x), int(y), n)[1])**2 for x, y, w in zip(z['a1'], z['a2'], z['w']))
print('q=3 n=7: %d squarefree sextics; sum T_r^2 = %d; H6_7/49 = %s; I_7 = %d' % (cnt, tot, H6 / 49, I))
