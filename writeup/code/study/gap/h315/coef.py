"""P2: the Fourier coefficient of the signed window indicator.

g(u) = +1 on ({u} in (1-d,1)), -1 on ({u} in [0,d)), 0 else;  d = 1/M.
Claim: ghat(m) = 2 i sin^2(pi m / M) / (pi m) for m != 0, and ghat(0) = 0.
"""
import json
import math
import mpmath as mp
import sympy as sp

mp.mp.dps = 30

out = {"symbolic": None, "numeric": []}

# --- symbolic ---------------------------------------------------------------
u = sp.Symbol('u'); m = sp.Symbol('m', integer=True, positive=True); Msym = sp.Symbol('M', positive=True)
d = 1 / Msym
I1 = sp.integrate(sp.exp(-2 * sp.pi * sp.I * m * u), (u, 1 - d, 1))
I2 = sp.integrate(sp.exp(-2 * sp.pi * sp.I * m * u), (u, 0, d))
ghat = sp.simplify(I1 - I2)
claim = 2 * sp.I * sp.sin(sp.pi * m / Msym) ** 2 / (sp.pi * m)
# e(-m) = 1 only for integer m; substitute that identity explicitly
ghat_int = sp.simplify(ghat)  # m declared integer, so e(-m) = e(m) = 1 is applied by sympy
diff = sp.simplify(sp.expand_complex(sp.simplify(ghat_int - claim)))
out["symbolic"] = {"ghat": sp.srepr(sp.simplify(ghat_int))[:200], "difference": str(diff)}
print("symbolic difference (should be 0):", diff)

# --- numeric ----------------------------------------------------------------
worst = 0.0
for M in (8, 32):
    dd = mp.mpf(1) / M
    for mm in range(1, 51):
        f = lambda t: mp.e ** (-2j * mp.pi * mm * t)
        num = mp.quad(f, [1 - dd, 1]) - mp.quad(f, [0, dd])
        cl = 2j * mp.sin(mp.pi * mm / M) ** 2 / (mp.pi * mm)
        e = abs(num - cl)
        worst = max(worst, float(e))
        if mm <= 3:
            out["numeric"].append({"M": M, "m": mm, "num": str(num), "closed": str(cl),
                                   "abs_err": float(e)})
print("worst absolute error over m<=50, M in {8,32}: %.3e" % worst)
out["worst_abs_err"] = worst
out["P2"] = bool(diff == 0 and worst < 1e-9)
print("P2:", out["P2"])
json.dump(out, open("coef.json", "w"), indent=1)
