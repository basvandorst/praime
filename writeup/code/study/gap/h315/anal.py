"""h315 analysis: consecutive-scale exponents in l, clause verdicts, error curves."""
import json
import math

import numpy as np

d = json.load(open("main.json"))
S = d["summary"]
rows = d["rows"]


def expo(a, b, la, lb):
    return math.log(b / a) / math.log(lb / la)


print("scale table")
print("%-10s %7s %7s %8s %8s %9s %8s %8s %8s" %
      ("Y", "l_med", "Hmin", "Hmin/l", "B/|D|", "|D|/sqS", "Um/sqL", "ratio", "nint0"))
for s in S:
    print("%-10s %7.1f %7.1f %8.3f %8.3f %9.4f %8.4f %8.4f %5d/%d" %
          ("1e%d" % round(math.log10(s["Y"])), s["l_med"], s["Hmin_med"], s["Hmin_over_l_med"],
           s["B_over_Delta_med"], s["absDelta_over_sqrtS_med"], s["Um_med"],
           s["Um_ratio_med"], s["n_nint0"], s["n"]))

print("\nconsecutive exponents in l_med")
names = ["Hmin_med", "B_over_Delta_med", "absDelta_over_sqrtS_med", "Um_med"]
exps = {}
for nm in names:
    e = [expo(S[i][nm], S[i + 1][nm], S[i]["l_med"], S[i + 1]["l_med"]) for i in range(len(S) - 1)]
    exps[nm] = e
    print("  %-26s %s" % (nm, " ".join("%+.4f" % x for x in e)))

# unregistered diagnostics: separate the ratio into its two factors
print("\nunregistered: the shortfall split into numerator and denominator")
for s in S:
    Bopt = s["B_over_Delta_med"] * s["absDelta_over_sqrtS_med"] * math.sqrt(
        s["S_over_l_med"] * s["l_med"])
    print("  1e%d  B_opt/sqrt(l) = %.4f   median|Delta|/l^(1/4) = %.4f" %
          (round(math.log10(s["Y"])), Bopt / math.sqrt(s["l_med"]),
           s["absDelta_over_sqrtS_med"] * math.sqrt(s["S_over_l_med"] * s["l_med"])
           / s["l_med"] ** 0.25))

# median error curve vs H/l, pooled per scale
print("\nmedian |S(H) - Delta| against H/l (pieces with nint = 0)")
for s in S:
    rs = [r for r in rows[str(s["Y"])] if r["nint"] == 0]
    buckets = {}
    for r in rs:
        for g, e in r["err_grid"].items():
            k = round(math.log(int(g) / r["l"]) / math.log(2))
            buckets.setdefault(k, []).append(e)
    ks = sorted(buckets)
    print("  1e%d " % round(math.log10(s["Y"])) +
          "  ".join("H/l=2^%+d:%.3g" % (k, float(np.median(buckets[k])))
                    for k in ks if -6 <= k <= 5))

# clause verdicts
print("\nCLAUSES")
P1a = all(s["inter_total"] == 0 for s in S)
P1b = all(0.5 <= s["S_over_l_med"] / s["S_over_l_pred"] <= 2.0 for s in S)
P1c = all(0.35 <= s["absDelta_over_sqrtS_med"] <= 1.40 for s in S)
print("P1(a) 0 intersections      :", P1a)
print("P1(b) |S|/l within 2x pred :", P1b,
      ["%.3f" % (s["S_over_l_med"] / s["S_over_l_pred"]) for s in S])
print("P1(c) |D|/sqrt|S| in band  :", P1c)

# P3: median error decreasing in H, below 1.0 at the largest H
p3 = []
for s in S:
    rs = [r for r in rows[str(s["Y"])] if r["nint"] == 0]
    gs = sorted(int(g) for g in rs[0]["err_grid"])
    meds = []
    for g in gs:
        v = [r["err_grid"][str(g)] for r in rs if str(g) in r["err_grid"]]
        if v:
            meds.append((g, float(np.median(v))))
    dec = meds[-1][1] < meds[len(meds) // 3][1] < meds[0][1]
    p3.append((dec, meds[-1][1]))
    print("P3  1e%d  median err at H=1: %.4g  at H_max: %.4g  decreasing: %s" %
          (round(math.log10(s["Y"])), meds[0][1], meds[-1][1], dec))
P3 = all(a and b < 1.0 for a, b in p3)
print("P3 verdict:", P3)

P4 = (all(0.4 <= s["Um_med"] <= 2.5 for s in S) and
      all(0.5 <= s["Um_ratio_med"] <= 2.0 for s in S))
print("P4 |U_m| at the sqrt floor :", P4)

P5 = all(0.15 <= e <= 0.40 for e in exps["B_over_Delta_med"])
print("P5 shortfall exponent in [0.15,0.40]:", P5,
      ["%.4f" % e for e in exps["B_over_Delta_med"]])

P6 = all(0.80 <= e <= 1.30 for e in exps["Hmin_med"])
print("P6 H_min exponent in [0.80,1.30]:", P6, ["%.4f" % e for e in exps["Hmin_med"]])

json.dump({"exponents": exps,
           "P1a": P1a, "P1b": P1b, "P1c": P1c, "P3": P3, "P4": P4, "P5": P5, "P6": P6},
          open("anal.json", "w"), indent=1)
