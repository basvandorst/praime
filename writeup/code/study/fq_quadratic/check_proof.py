"""Check of section 9: T_a = T_ab = T_P = T for n >= 3, with T from the Moebius formula; W1 = q(T^2 - I), W2 = q W0 + (q-1) W1."""
import sys
sys.path.insert(0, '.')
from fqvar import irreducibles, jacobi, monics, pgcd, deriv, deg
from sympy import mobius, divisors
ok = True
for q, n in [(3,3),(3,4),(3,5),(3,6),(3,7),(3,8),(5,3),(5,4),(5,5),(7,3),(7,4)]:
    irr = irreducibles(n, q); I = len(irr)
    In = {j: len(irreducibles(j, q)) for j in range(1, n + 1)}
    # formula
    def E0(m): return sum((m // k) * In[m // k] for k in divisors(m) if k % 2 == 0 and k > 1)
    odd = [k for k in divisors(n) if k % 2 == 1]
    S0 = -sum(mobius(k) * E0(n // k) for k in odd) / n if n % 2 == 0 else 0.0
    sigma = sum(mobius(k) for k in odd) / n
    T_formula = S0 + sigma if n % 2 == 0 else 0.0
    # direct
    Ts = {}
    for h in monics(1, q): Ts[('a', h)] = sum(jacobi(f, h, q) for f in irr)
    for h in monics(2, q):
        sq = deg(pgcd(h, deriv(h, q), q)) >= 1
        if sq: continue
        kind = 'P' if not any(deg(pgcd(h, l, q)) >= 1 for l in monics(1, q)) else 'ab'
        Ts[(kind, h)] = sum(jacobi(f, h, q) for f in irr)
    vals = {k: set(v for (kk, h), v in Ts.items() if kk == k) for k in ('a', 'ab', 'P')}
    W0 = I * (I - 1); W1 = sum(v * v - I for (k, h), v in Ts.items() if k == 'a')
    W2 = q * W0 + sum(v * v - I for (k, h), v in Ts.items() if k != 'a')
    good = all(len(s) == 1 for s in vals.values()) and vals['a'] == vals['ab'] == vals['P'] == {round(T_formula)} and abs(T_formula - round(T_formula)) < 1e-9 and W2 == q * W0 + (q - 1) * W1
    ok &= good
    print('q=%d n=%d I=%d  T direct a/ab/P = %s %s %s  T formula = %.3f  W2 = qW0+(q-1)W1: %s  %s' % (q, n, I, sorted(vals['a']), sorted(vals['ab']), sorted(vals['P']), T_formula, W2 == q * W0 + (q - 1) * W1, 'PASS' if good else 'FAIL'))
print('PASS' if ok else 'FAIL')
