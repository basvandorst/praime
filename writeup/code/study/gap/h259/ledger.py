"""Idea 36: the duality ledger. Exact symbolic + exact-rational checks only."""
import sympy as sp
from fractions import Fraction as F
from math import isqrt
import json

x, Y, d = sp.symbols('x Y d', positive=True)
f = Y / x

def piece_len(dd):
    return (x**(dd + 2) / Y)**sp.Rational(1, dd + 1)

def deriv_abs(k):
    return sp.simplify(sp.Abs(sp.diff(f, x, k)))

out = {"C1": [], "C2": [], "C3": []}

# C1: l_d(x) = 1  <=>  x = Y^(1/(d+2))
for dd in range(1, 6):
    sol = sp.solve(sp.Eq(piece_len(dd), 1), x)
    pred = Y**sp.Rational(1, dd + 2)
    ok = any(sp.simplify(s - pred) == 0 for s in sol)
    out["C1"].append({"d": dd, "solution": str(sol[0]), "equals Y^(1/(d+2))": bool(ok)})

# C2: |f^(d+1)| = 1  <=>  x = ((d+1)! Y)^(1/(d+2))
for dd in range(1, 6):
    k = dd + 1
    sol = sp.solve(sp.Eq(sp.diff(f, x, k) * (-1)**k, 1), x)
    pred = (sp.factorial(k) * Y)**sp.Rational(1, dd + 2)
    ok = any(sp.simplify(s - pred) == 0 for s in sol)
    const = sp.nsimplify(sp.factorial(k)**sp.Rational(1, dd + 2))
    out["C2"].append({"d": dd, "solution": str(sol[0]), "equals ((d+1)!Y)^(1/(d+2))": bool(ok),
                      "constant (d+1)!^(1/(d+2))": float(const)})

# C3: fixed point of the order-d duality, c_d = |f^(d)| = 1
for k in range(1, 5):
    sol = sp.solve(sp.Eq(sp.diff(f, x, k) * (-1)**k, 1), x)
    out["C3"].append({"order d": k, "c_d": str(deriv_abs(k)), "fixed point": str(sp.simplify(sol[0])),
                      "exponent": str(sp.Rational(1, k + 1))})

# C3 exact: at x = sqrt(Y) for perfect-square Y, c_1 = Y/x^2 = 1 exactly
bad = 0
for r in range(2, 2000):
    Yv = r * r
    if F(Yv, isqrt(Yv)**2) != 1:
        bad += 1
out["C3_exact_failures"] = bad
out["C3_exact_tested"] = 1998

print(json.dumps(out, indent=1))
json.dump(out, open("ledger.json", "w"), indent=1)
