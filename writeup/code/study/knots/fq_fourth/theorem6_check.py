# Theorem 6 (n = 3, d = 3): 81 M4 = 2 q^3 (q^2-1)(3q^4+3q^3+3q^2+q+1) + q(q-1)(q+4) tau(q); 9 M2 = q^2 (q^2-1)(2q^2+1).
# Check against exact Jacobi-symbol data (rows.jsonl, m4.py logs) and Birch point-count data; derive F_6 and verify; kappa4 closed form.
import json, sympy
x, t = sympy.symbols('q tau')
def tau_list(N):
    c = [0] * (N + 1); c[0] = 1
    for k in range(1, N + 1):
        for _ in range(24):
            for i in range(N, k - 1, -1): c[i] -= c[i - k]
    return c
T = tau_list(80); tau = lambda q: T[q - 1]
M4f = (2 * x**3 * (x**2 - 1) * (3*x**4 + 3*x**3 + 3*x**2 + x + 1) + x * (x - 1) * (x + 4) * t) / 81
M2f = x**2 * (x**2 - 1) * (2*x**2 + 1) / 9
data = {3: (152, 2024), 5: (3400, 183400), 7: (25872, 3313968), 11: (392040, 201335640), 13: (1069432, 826769944), 17: (5354592, 8812749408), 19: (10440120, 26193727560)}
for q, (m2, m4) in data.items():
    assert M2f.subs(x, q) == m2 and M4f.subs({x: q, t: tau(q)}) == m4, q
print('Jacobi-symbol data q = 3..19: M2, M4 closed forms PASS')
rows = {int(k): v for k, v in json.load(open('birch_rows.json')).items()}
F = [x**3 - x**2, x**4 - x**3 - x**2 + x, 2*x**5 - 2*x**4 - 3*x**3 + 2*x**2 + x, 5*x**6 - 5*x**5 - 9*x**4 + 4*x**3 + 4*x**2 + x,
     14*x**7 - 14*x**6 - 28*x**5 + 8*x**4 + 13*x**3 + 6*x**2 + x, 42*x**8 - 42*x**7 - 90*x**6 + 15*x**5 + 40*x**4 + 26*x**3 + 8*x**2 + x - x*(x-1)*t]
F6 = sympy.expand(81 * M4f + 4*(3*x+1)*F[5] - 6*(3*x+1)**2*F[4] + 4*(3*x+1)**3*F[3] - (3*x+1)**4*F[2])
print('F_6 =', sympy.collect(F6, t))
for q, r in rows.items():
    for R in range(6): assert F[R].subs({x: q, t: tau(q)}) == r['F'][R], (q, R)
    assert F6.subs({x: q, t: tau(q)}) == r['F'][6], q
    assert M4f.subs({x: q, t: tau(q)}) == r['M4'] and M2f.subs(x, q) == r['M2']
print('Point-count data q = 5..71: F_0..F_6, M2, M4 PASS (%d primes)' % len(rows))
ng = x**2 * (x - 1); I = (x**3 - x) / 3
k4 = sympy.factor(M4f / ng - 3 * (M2f / ng) ** 2); print('kappa4 =', k4)
print('kappa4 / I^2 =', sympy.factor(k4 / I**2))
print('plateau q->oo:', sympy.limit((k4 / I**2).subs(t, 0), x, sympy.oo), ' (Rains/USp: -3(n-1)/n^2 = -2/3)')
print('series in 1/q of the polynomial part:', sympy.series((k4 / I**2).subs(t, 0), x, sympy.oo, 4))
print('tau term:', sympy.factor(sympy.diff(k4 / I**2, t)), '~ tau/(9 q^6) ~ q^(-1/2)')
