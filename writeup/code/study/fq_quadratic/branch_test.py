import sys, sympy as sp, random
sys.path.insert(0, '.')
import m2_check as M, w1_theory as W
q = 7
def symchar(i, t):   # h_i(alpha, beta), alpha + beta = t, alpha beta = q (Chebyshev-type recursion)
    h = [1, t]
    for k in range(2, i + 1): h.append(t * h[k - 1] - q * h[k - 2])
    return h[i]
for ab in [(1,1),(2,0),(2,2),(3,1),(4,0),(4,2),(3,3)]:
    m = W.branching(*ab)
    bad = 0
    for trial in range(20):
        t1, t2 = random.randint(-5, 5), random.randint(-5, 5)
        lhs = M.chi(ab, -(t1 + t2), t1 * t2 + 2 * q, q)
        rhs = sum(c * symchar(i, t1) * symchar(j, t2) for (i, j), c in m.items())
        if lhs != rhs: bad += 1; ex = (t1, t2, lhs, rhs)
    print(ab, 'branching mismatches:', bad, ex if bad else '', ' dim check:', M.chi(ab, -2 * 2 * 1, 0, 1) if False else '')
# also: is chi evaluated at the identity-like element right? dim V_{a,b} = chi at eigenvalues all 1 (q = 1): a1 = -4, a2 = 6
for ab in [(1,1),(2,0),(2,2),(3,1),(4,0)]:
    a, b = ab; dim = (a + 2) * (b + 1) * (a - b + 1) * (a + b + 3) // 6
    print(ab, 'dim', dim, 'chi(q=1, a1=-4, a2=6) =', M.chi(ab, -4, 6, 1))
