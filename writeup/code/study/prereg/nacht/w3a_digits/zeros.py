import cmath, sys
from math import pi, sqrt
from fractions import Fraction
from dirichlet import *

def roots(coeffs):
    c = list(coeffs)
    while c and abs(c[-1]) < 1e-9: c.pop()
    deg = len(c) - 1
    if deg <= 0: return []
    lead = c[-1]; c = [x / lead for x in c]
    z = [(0.4 + 0.9j) ** k for k in range(deg)]
    for it in range(2000):
        nz = []
        for i in range(deg):
            num = sum(c[k] * z[i] ** k for k in range(deg + 1))
            den = 1
            for j in range(deg):
                if j != i: den *= (z[i] - z[j])
            nz.append(z[i] - num / den)
        if max(abs(a - b) for a, b in zip(z, nz)) < 1e-15: z = nz; break
        z = nz
    return z

def ratang(x, maxden=64):
    f = Fraction(x).limit_denominator(maxden)
    return f, abs(float(f) - x)

K = int(sys.argv[1])
E, ms, G, D, chars = setup(K)
summary = {}
for c in chars:
    if not any(c): continue
    A = L_coeffs(c, K, E, ms, G, D)
    A = [round(a.real, 9) + 1j * round(a.imag, 9) for a in A]
    rs = roots(A)
    inv = [1 / r for r in rs]
    desc = []
    for rho in inv:
        mod = abs(rho)
        if abs(mod - 1) < 1e-6: desc.append("1*e(%s)" % ratang(cmath.phase(rho) / (2 * pi))[0]); continue
        f, err = ratang(cmath.phase(rho) / (2 * pi))
        desc.append("r2*e(%s)%s" % (f, "" if err < 1e-9 else "~%.4f" % (cmath.phase(rho) / (2 * pi))) if abs(mod - sqrt(2)) < 1e-6 else "|%.4f|" % mod)
    order = max(2 ** E[m] // __import__('math').gcd(c[i], 2 ** E[m]) for i, m in enumerate(ms))
    key = " ".join(sorted(desc))
    summary.setdefault((order, key), 0)
    summary[(order, key)] += 1
for (order, key), v in sorted(summary.items()):
    print("order %d x%d: %s" % (order, v, key))
