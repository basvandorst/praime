"""P4 and P6: the provable first-piece value, and float-vs-exact. Section 346."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import json
from fractions import Fraction
import numpy as np
from vlib import V_float, V_exact

out = {}

# --- P4: at Y = 10^12, X = 10^6, beta_first = 1 exactly, so V must be n^2 ---
Y = 10**12
X = 10**6
p4 = []
for n in (10, 100, 1000):
    ve = V_exact(Y, X, n)
    vf = V_float(Y, X, n)
    p4.append({"n": n, "V_exact": str(ve), "is_n2": ve == n * n, "V_float": vf})
out["P4"] = p4
print("P4  (expect V = n^2 exactly):")
for e in p4:
    print("   n=%5d  V_exact=%-12s  == n^2 ? %s   V_float=%.6f"
          % (e["n"], e["V_exact"], e["is_n2"], e["V_float"]))

# --- P6: float vs exact at n = 1000 over 20 band beta ---
rng = np.random.default_rng(20261227301)
Y = 10**12
X = 10**6
xs = rng.integers(X + 1, 2 * X + 1, size=20)
worst = 0.0
rows = []
for x in xs:
    x = int(x)
    ve = V_exact(Y, x, 1000)
    vf = V_float(Y, x, 1000)
    rel = abs(vf - float(ve)) / abs(float(ve))
    worst = max(worst, rel)
    rows.append({"x": x, "V_exact": float(ve), "V_float": vf, "rel": rel})
out["P6"] = {"worst_rel": worst, "n": 1000, "rows": rows}
print("\nP6  worst relative float-vs-exact error at n=1000 over 20 beta: %.3e  (registered < 1e-9)" % worst)
print("    V values ranged %.3f to %.3f" % (min(r["V_exact"] for r in rows),
                                           max(r["V_exact"] for r in rows)))

json.dump(out, open("check.json", "w"), indent=1)
