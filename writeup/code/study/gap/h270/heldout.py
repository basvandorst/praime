"""Idea 50, held-out scale: one random non-power-of-ten Y near 10^13, P1/P2/P4/P5/P7."""
import json, math, random, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
import shell as S, bal as B, gaps as G

rnd = random.Random(31337)
Y = rnd.randrange(10**13, 2 * 10**13)
print("held-out Y =", Y)
res = {"Y": Y}
res["P1_P2_P3_P4"] = S.run([Y], [32, 100, 316], "heldout_1e13")
r = res["P1_P2_P3_P4"]
print("P1", r["P1"]); print("P4", r["P4"])
for d in r["P3"]: print("  P3 M=%d ratio %.4f pred %.4f rel %.4f" % (d["M"], d["ratio"], d["pred"], d["rel"]))
for d in r["P2"]: print("  P2 M=%d nd_rho %.3f rect_rho %s" % (d["M"], d["nd_rho"], d["rect_rho"]), d["nd_bins"])
A, (M, cost, nd) = B.curve(Y)
res["P5"] = {"A": A, "Mstar": M, "cost": cost, "Hstar": A / M,
             "Hstar_over_pred": (A / M) / (Y ** 0.25 / math.sqrt(2)),
             "Mstar_over_pred": M / (math.sqrt(2) * Y ** 0.25),
             "cost_over_ref": cost / (2 * math.sqrt(2) * Y ** 0.25)}
print("P5", {k: (round(v, 4) if isinstance(v, float) else v) for k, v in res["P5"].items()})
res["P7"] = [G.stats(Y, M) for M in (32, 100)]
for s in res["P7"]: print("P7", s)
json.dump(res, open("heldout.json", "w"), indent=1, default=str)
