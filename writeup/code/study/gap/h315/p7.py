"""P7: do two pieces at different Y with matching quadratic phase data give matching |U_m|?

The phase of U_m is m*Y*(x0^2 - x0 t + t^2)/x0^3.  Its second difference in t is 2 m Y/x0^3
= 2 m gamma; its first difference at t = 0 is m*Y*(1 - x0)/x0^3 (mod 1).  A matched pair needs
(2 gamma mod 1, linear coeff mod 1, l) to agree.
"""
import json
import math

import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fractions import Fraction
from core import piece, Mop

CAND = []
for Y in (10 ** 6, 10 ** 7, 10 ** 8, 3 * 10 ** 6, 7 * 10 ** 7):
    X = math.isqrt(Y)
    for x0 in range(X + 2, 2 * X + 1, max(1, (X - 2) // 60)):
        l = round((x0 ** 4 / Y) ** (1.0 / 3.0))
        if l < 50:
            continue
        g2 = float(Fraction(2 * Y, x0 ** 3) % 1)          # second difference, m = 1
        lin = float(Fraction(Y * (1 - x0), x0 ** 3) % 1)  # first difference at t = 0
        CAND.append({"Y": Y, "x0": x0, "l": l, "g2": g2, "lin": lin})

best = None
for i in range(len(CAND)):
    for j in range(i + 1, len(CAND)):
        a, b = CAND[i], CAND[j]
        if a["Y"] == b["Y"]:
            continue
        if abs(a["l"] - b["l"]) / max(a["l"], b["l"]) > 0.02:
            continue
        d2 = min(abs(a["g2"] - b["g2"]), 1 - abs(a["g2"] - b["g2"]))
        dl = min(abs(a["lin"] - b["lin"]), 1 - abs(a["lin"] - b["lin"]))
        score = d2 + dl
        if best is None or score < best[0]:
            best = (score, a, b, d2, dl)

out = {"n_candidates": len(CAND)}
if best is None:
    out["verdict"] = "untestable: no pair with l within 2 %"
    print(out["verdict"])
else:
    score, a, b, d2, dl = best
    print("best matched pair: ", a, b, "  d(2gamma)=%.3g  d(lin)=%.3g" % (d2, dl))
    vals = []
    for p in (a, b):
        l, D, r = piece(p["Y"], p["x0"])
        M = Mop(l)
        s = 0j
        for rt in r:
            q = rt / D
            s += complex(math.cos(2 * math.pi * q), math.sin(2 * math.pi * q))
        vals.append({"Y": p["Y"], "x0": p["x0"], "l": l, "M": M, "absU1": abs(s),
                     "absU1_over_sqrtl": abs(s) / math.sqrt(l)})
    rel = abs(vals[0]["absU1"] - vals[1]["absU1"]) / max(vals[0]["absU1"], vals[1]["absU1"])
    out.update({"pair": vals, "d2gamma": d2, "dlin": dl, "rel_diff_absU1": rel,
                "match_quality": "exact phase match requires d2,dlin ~ 0",
                "P7": bool(rel <= 0.05 and d2 < 1e-3 and dl < 1e-3)})
    print("relative difference in |U_1|: %.4f" % rel)
    print("P7 (needs rel<=0.05 AND a genuine phase match):", out["P7"])
json.dump(out, open("p7.json", "w"), indent=1)
