"""h295 / section 340 -- HELD-OUT run.  One random non-power-of-ten Y near 1e13,
drawn from the registered seed 340291.  Run after VERDICT_BEFORE_HELDOUT.txt was hashed.

(ulimit -v 1500000; timeout 900 nice /home/bas/praime/.venv/bin/python -I heldout.py)
"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h295")
from runs import floors, breaks, min_intervals, linear_on
from main import band_counts, p2_generic, piece_compare, nwrap_formula, V_CONST
from law import integral_norm_gamma

SEED = 340291
rng = np.random.default_rng(SEED)
Y = int(rng.integers(10 ** 13, 2 * 10 ** 13))
while Y % 10 == 0:
    Y += 1
print("held-out Y =", Y)

res = {"seed": SEED, "Y": Y}
A, bc, p1 = band_counts(Y)
rt, cube = Y ** 0.5, Y ** (1 / 3)
res["A"] = A
res["band"] = {str(d): bc[d] for d in bc}
res["K_over_sqrtY"] = {str(d): round(bc[d]["K"] / rt, 6) for d in bc}
res["K_over_Ycube"] = {str(d): round(bc[d]["K"] / cube, 4) for d in bc}
res["P1_linearity"] = {str(d): p1[d] for d in p1}

# H1: exponent against 1e12
prev = json.load(open("/home/bas/praime/writeup/code/study/gap/h295/main.json"))
e = {}
for d in (0, 1, 2, 3):
    k1 = prev["scales"]["1000000000000"]["band"][str(d)]["K"]
    e[str(d)] = round(math.log(bc[d]["K"] / k1) / math.log(Y / 10 ** 12), 5)
res["H1_exponent_vs_1e12"] = e

# H3: P1 with the derived side condition
cut = int(1.1 * (2 * Y) ** (1 / 3))
_, g = floors(Y, cut, A)
b = breaks(g, 2)
a, last, bad, nlong = 0, len(g) - 1, 0, 0
while a <= last:
    p = np.searchsorted(b, a, side="left")
    end = last if p >= len(b) else min(int(b[p]) + 2, last)
    if end - a + 1 > 6:
        nlong += 1
        if not linear_on(g, a, end):
            bad += 1
    a = end + 1
res["H3_side_condition"] = {"cut": cut, "n_runs_over_threshold": nlong, "n_nonlinear": bad}

# H4: generic piece and top piece
res["H4_generic_piece"] = piece_compare(Y, 0.6)
l = max(2, int(round((A ** 4 / Y) ** (1 / 3))))
x0 = A - l + 1
_, gt = floors(Y, x0, A)
K2t, lt = min_intervals(gt, 2)
nw = nwrap_formula(x0, l, Y - x0 * x0)
res["H4_top_piece"] = {"x0": x0, "l": l, "K_true_d2": int(K2t), "n338_wrap": int(nw),
                       "ratio_true_over_338": round(K2t / nw, 5),
                       "mean_run_len": round(float(np.mean(lt)), 4)}

# H5 and the law
res["H5_K1_over_V"] = round(bc[1]["K"] / (V_CONST * cube), 4)
s_top = float(integral_norm_gamma(Y, x0, A))
res["law_top_piece"] = {"sum_norm_gamma": round(s_top, 4),
                        "l2_over_A": round(l * l / A, 4),
                        "ratio": round(s_top / (l * l / A), 5)}
res["P2"] = p2_generic(Y)

print(json.dumps({k: v for k, v in res.items() if k != "P2"}, indent=1))
print("P2 frac_ok", res["P2"]["frac_ok"])
json.dump(res, open("/home/bas/praime/writeup/code/study/gap/h295/heldout.json", "w"),
          indent=1)
