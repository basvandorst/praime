"""Referee checks for the barrier-paper revision (h282, section 326).

Exact rationals and symbolic identities only; no floats where a rational will do.
Run: (ulimit -v 1500000; timeout 600 nice /home/bas/praime/.venv/bin/python -I chk.py)
"""
import json
from fractions import Fraction as F
from sympy import symbols, simplify, Rational, factorial, E as Euler

out = {}

# --- O9(a): C_d = ((4(d+1))^(d+1)/(d+1)!)^(1/(d+1)), claimed 5.656854, 6.603854, 7.228816 -> 4e
Cd = [round(((4 * (k + 1)) ** (k + 1) / float(factorial(k + 1))) ** (1 / (k + 1)), 6)
      for k in (1, 2, 3)]
out["Cd"] = {"computed": Cd, "claimed": [5.656854, 6.603854, 7.228816],
             "limit_4e": round(4 * float(Euler), 6), "claimed_limit": 10.873127}

# --- O9(b): the closed forms of Proposition 3
d, C = symbols('d C', positive=True)
T = (2 - C + C * d) / (2 * (d + 2 - C))
out["T_half_identity"] = str(simplify(T.subs(C, Rational(1, 2)) - (d + 3) / (2 * (2 * d + 3))))
out["T_at_C1"] = str(simplify(T.subs(C, 1)))
out["row"] = [str(F(k + 3, 2 * (2 * k + 3))) for k in range(1, 10)]

# --- O9(c): c**(d) = 2(d-1)/(3d-1) and the three verdicts
cstar = {k: F(2 * (k - 1), 3 * k - 1) for k in range(1, 9)}
out["cstarstar"] = {k: str(v) for k, v in cstar.items()}
out["deg2_impossible"] = cstar[2] < F(1, 2)
out["deg3_knife_edge"] = cstar[3] == F(1, 2)
out["deg4_slack"] = str(cstar[4] - F(1, 2))

# --- O9(d): the two caps on Li's degree and the unique optimum
curv = lambda R: F(R + 3, 4 * R + 6)
tab = lambda R: F(R * (R + 1), 2) / (3 * F(R * (R + 1), 2) + 1)
binding = {R: max(curv(R), tab(R)) for R in range(2, 9)}
out["binding"] = {R: str(v) for R, v in binding.items()}
out["argmin_R"] = min(binding, key=lambda R: binding[R])
out["window"] = [str(F(7, 22)), str(F(9, 28)), str(F(1, 3))]
out["window_ordered"] = F(7, 22) < F(9, 28) < F(1, 3)

# --- strengthening 1: Theorem BR's own bound already gives |E| < 1/2 at M >= 2 sqrt(l)
#     |E| <= |S|/M with |S| ~ 2l/M, so the bound is 2l/M^2, i.e. 1/8 at M = 4 sqrt(l).
out["BR_bound_at_4sqrtl"] = [str(F(2 * l, (4 * 4) * l)) for l in (100, 1000, 10000)]
out["BR_threshold_from_bound"] = "M >= 2*sqrt(l)  (2l/M^2 <= 1/2)"

print(json.dumps(out, indent=1, default=str))
with open("chk.json", "w") as fh:
    json.dump(out, fh, indent=1, default=str)
