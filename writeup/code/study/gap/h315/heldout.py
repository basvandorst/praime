"""Held-out scale: one random Y near 1e9, seed 20261227.  HMULT=4, 8 pieces (cost)."""
import json, math, random, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import main as M
from core import piece, Mop, delta_exact, band_x0, c_of

M.HMULT = 4
rng = random.Random(20261227)
Y = rng.randrange(10**9, 2*10**9)
print("held-out Y =", Y)
X, c = c_of(Y)
rows = M.run_scale(Y, 20261227, npiece=8)
s = M.summarise(rows, Y)
print(json.dumps(s, indent=1))

# first piece reported separately, with the section-352 family statistic
l0, D0, r0 = piece(Y, X)
M0 = Mop(l0)
g_c = min(c % X, X - (c % X))
fp = M.run_piece(Y, X)
fp_report = {"x0": X, "c": c, "c_over_x0": c / X, "g_c": g_c,
             "g_c_over_threshold": g_c / (X / M0), "in_352_family": bool(g_c < X / M0),
             "l": fp["l"], "Delta": fp["Delta"], "S": fp["S"],
             "Hmin": fp["Hmin"], "Hmin_over_l": fp["Hmin_over_l"],
             "Um_med": fp["Um_med"]}
print("first piece (separate):", json.dumps(fp_report, indent=1))
json.dump({"Y": Y, "summary": s, "rows": rows, "first_piece": fp_report},
          open("heldout.json", "w"), indent=1)
