"""Held-out Y, drawn from seed 20261227301+7 in [3e15, 9e15]. Section 346.

Run only after VERDICT_BEFORE_HELDOUT.txt was written and hashed (19:18:30 UTC).
"""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from median import run, slopes, NS

rng = np.random.default_rng(20261227301 + 7)
Yh = int(rng.integers(3 * 10**15, 9 * 10**15))
if math.isqrt(Yh) ** 2 == Yh:
    Yh += 1
print("HELD OUT  Y = %d   (X = %d)" % (Yh, math.isqrt(Yh)))

ns = NS[:-1]                      # 10 .. 1e6
res, _ = run(Yh, "held", ns=ns)
sl = slopes(res, ns)

print("\n  held-out decade slopes  [pre-stated: within 0.05 of main, strictly falling]")
main = json.load(open("median.json"))["main"]
ms = {(s["n1"], s["n2"]): s["slope"] for s in main["slopes"]}
ok_s = True
for s in sl:
    d = s["slope"] - ms[(s["n1"], s["n2"])]
    flag = "ok" if abs(d) <= 0.05 else "MISS"
    if abs(d) > 0.05:
        ok_s = False
    print("    %-8d -> %-9d  s = %.4f +- %.4f   main %.4f   diff %+.4f  %s"
          % (s["n1"], s["n2"], s["slope"], s["slope_se"], ms[(s["n1"], s["n2"])], d, flag))
falling = all(sl[i]["slope"] > sl[i + 1]["slope"] for i in range(len(sl) - 1))
print("    strictly falling: %s" % falling)

print("\n  scale-freeness in Y  [pre-stated: median V within 15 %% of main at every n]")
ok_m = True
for n in ns:
    mm = main["res"][str(n)]["median"]
    hh = res[n]["median"]
    rel = (hh - mm) / mm
    flag = "ok" if abs(rel) <= 0.15 else "MISS"
    if abs(rel) > 0.15:
        ok_m = False
    print("    n=%-9d held %9.4f   main %9.4f   rel %+.3f  %s" % (n, hh, mm, rel, flag))

json.dump({"Y": Yh, "res": {str(k): v for k, v in res.items()}, "slopes": sl,
           "slopes_within_005": ok_s, "strictly_falling": falling,
           "medians_within_15pct": ok_m},
          open("heldout.json", "w"), indent=1)
print("\nP7: slopes %s ; falling %s ; scale-free %s"
      % ("HOLD" if ok_s else "FAIL", falling, "HOLD" if ok_m else "FAIL"))
