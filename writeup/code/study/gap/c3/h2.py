# H2: Pellet-Stickelberger/Swan for q = 3: mu(f) = (-1)^n chi2(disc f); interval Moebius sums as discriminant character sums.
import sympy as sp, itertools, numpy as np
t = sp.symbols('t'); q = 3
def chi2(a): a %= q; return 0 if a == 0 else (1 if a == 1 else -1)
checks = fails = 0; mu = {}
for n in range(2, 7):
    for co in itertools.product(range(q), repeat=n):
        f = sp.Poly([1] + list(co), t)
        fl = sp.Poly(f.as_expr(), t, modulus=q).factor_list()[1]
        m = 0 if any(e > 1 for _, e in fl) else (-1)**len(fl)
        sw = (-1)**n * chi2(int(sp.discriminant(f.as_expr(), t)))
        checks += 1; fails += (m != sw); mu[(n,) + co] = m
print("Swan identity q=3, degrees 2..6: checks", checks, "failures", fails)
# interval sums of mu over I(g, k): size 3^k; compare rms with sqrt(3^k) (no bias expected, no closed form found)
for n in (6,):
    for k in (1, 2, 3):
        S = {}
        for key, m in mu.items():
            if key[0] == n: S[key[1:n - k + 1]] = S.get(key[1:n - k + 1], 0) + m
        v = np.array(list(S.values())); print("n", n, "k", k, "intervals", len(v), "rms of interval mu-sum %.3f" % np.sqrt((v**2).mean()), "sqrt(q^k) %.3f" % np.sqrt(q**k), "max |sum|", int(np.abs(v).max()))
