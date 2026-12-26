"""P1: the (d+1)-st divided difference of Y/t over d+2 nodes is (-1)^(d+1) Y / prod(t_i).

Symbolic (sympy, exact rational) and integer-exact numerical check.
Also the forward-difference form and the node-product identity used by Lemma 2_d.
"""
import json
from fractions import Fraction

import sympy as sp


def divided_difference(vals, nodes):
    """Newton divided difference of f at the given nodes, exact (Fraction/Rational)."""
    n = len(nodes)
    tab = list(vals)
    for k in range(1, n):
        for i in range(n - 1, k - 1, -1):
            tab[i] = (tab[i] - tab[i - 1]) / (nodes[i] - nodes[i - k])
    return tab[n - 1]


out = {"symbolic": {}, "numeric": {}, "forward": {}}

# --- symbolic, general nodes --------------------------------------------------
Y = sp.symbols("Y", positive=True)
for d in range(1, 7):
    ts = sp.symbols(f"t0:{d + 2}", positive=True)
    vals = [Y / t for t in ts]
    dd = sp.simplify(divided_difference(vals, list(ts)))
    claim = (-1) ** (d + 1) * Y / sp.prod(ts)
    ok = sp.simplify(dd - claim) == 0
    out["symbolic"][d] = {"general_nodes_exact": bool(ok)}

# --- symbolic, consecutive integer nodes + forward difference ------------------
x = sp.symbols("x", positive=True)
for d in range(1, 7):
    nodes = [x + i for i in range(d + 2)]
    vals = [Y / t for t in nodes]
    dd = sp.simplify(divided_difference(vals, nodes))
    claim = (-1) ** (d + 1) * Y / sp.prod(nodes)
    out["symbolic"][d]["consecutive_exact"] = bool(sp.simplify(dd - claim) == 0)
    # forward difference Delta^{d+1} f(x) = (d+1)! * divided difference
    fwd = sum((-1) ** (d + 1 - i) * sp.binomial(d + 1, i) * (Y / (x + i))
              for i in range(d + 2))
    out["forward"][d] = bool(sp.simplify(fwd - sp.factorial(d + 1) * claim) == 0)

# --- integer-exact numerics (Fractions, no floats) ----------------------------
for d in (1, 2, 3, 4):
    rows = []
    for (Yv, xv) in ((10**8, 97), (10**8, 4637), (10**10, 2154), (10**10, 99991),
                     (10**12, 10**4 + 7)):
        nodes = [Fraction(xv + i) for i in range(d + 2)]
        vals = [Fraction(Yv) / t for t in nodes]
        dd = divided_difference(vals, nodes)
        prod = 1
        for i in range(d + 2):
            prod *= (xv + i)
        claim = Fraction((-1) ** (d + 1) * Yv, prod)
        rows.append({"Y": Yv, "x": xv, "exact": dd == claim,
                     "value": float(dd), "magnitude_over_Y_x_dplus2":
                     float(abs(dd) * xv ** (d + 2) / Yv)})
    out["numeric"][d] = rows

# --- the constants of Lemma 2_d ----------------------------------------------
import math
consts = {}
for d in range(1, 25):
    C_d = ((4 * (d + 1)) ** (d + 1) / math.factorial(d + 1)) ** (1 / (d + 1))
    W_d = max(2 * (d + 1), 4 * C_d)
    xstar = (math.factorial(d + 1) / 2 ** (d + 1)) ** (1 / (d + 2))
    consts[d] = {"C_d": round(C_d, 6), "W_d": round(W_d, 4),
                 "xstar_coeff": round(xstar, 6)}
consts["limit_4e"] = round(4 * math.e, 6)
out["constants"] = consts

print(json.dumps(out, indent=1, default=str))
with open("dd_identity.json", "w") as fh:
    json.dump(out, fh, indent=1, default=str)
