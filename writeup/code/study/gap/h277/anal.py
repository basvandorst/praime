import sys, os, json, math, statistics as st
import numpy as np
d = json.load(open(sys.argv[1] if len(sys.argv)>1 else "route1_main.json"))
rows = [r for r in d["rows"] if r["Hstar"]]
def fit(sub):
    x = np.log([r["l"] for r in sub]); y = np.log([r["Hstar"] for r in sub])
    n = len(x)
    if n < 3: return None
    b, a = np.polyfit(x, y, 1)
    res = y - (a + b*x); s2 = float(res@res)/(n-2)
    se = math.sqrt(s2/float(((x-x.mean())**2).sum()))
    return b, se, n, float(np.exp(a))
print("=== P2: OLS slope of log H* on log l ===")
for lab in dict.fromkeys(r["scale"] for r in rows):
    sub = [r for r in rows if r["scale"]==lab]
    f = fit(sub)
    if f: print("  %-7s slope %+6.4f +/- %.4f  (n=%d, prefactor %.3f)" % (lab, f[0], f[1], f[2], f[3]))
f = fit(rows); print("  %-7s slope %+6.4f +/- %.4f  (n=%d, prefactor %.3f)" % ("POOLED", f[0], f[1], f[2], f[3]))
print("=== P3/P4: ratios ===")
rl = [r["ratio_l"] for r in rows]; rd = [r["ratio_lnD"] for r in rows]
big = [r for r in rows if r["l"]>=20]
print("  median H*/l = %.4f   (min %.3f max %.3f)   frac >= 1: %.3f  n=%d"
      % (st.median(rl), min(rl), max(rl), sum(1 for v in rl if v>=1)/len(rl), len(rl)))
print("  median H*/(l lnD) = %.4f  [registered band 0.3-4.0]" % st.median(rd))
print("  median H*/(l lnD) over l>=20 = %.4f (n=%d)" % (st.median([r["ratio_lnD"] for r in big]), len(big)))
print("  median H*/l over l>=20 = %.4f" % st.median([r["ratio_l"] for r in big]))
print("=== P5: L1 mass of the Fourier coefficients ===")
l1 = [r["l1_star"] for r in rows if r["l1_star"]]
print("  median sum|c_h| over |h|<=H* = %.4f  (max %.4f)  => eps < %.2e suffices"
      % (st.median(l1), max(l1), 1/(2*max(l1))))
print("  median sum|c_h| to Hcap = %.4f" % st.median([r["l1_cap"] for r in rows]))
print("=== sizes ===")
print("  median |S| = %.1f  median l = %.1f  median |S|/sqrt(l) = %.4f  median |delta| = %.1f"
      % (st.median([r["S"] for r in rows]), st.median([r["l"] for r in rows]),
         st.median([r["S"]/math.sqrt(r["l"]) for r in rows]),
         st.median([abs(r["delta"]) for r in rows])))
print("  median H*/|S| = %.3f   min %.3f" % (st.median([r["Hstar"]/r["S"] for r in rows if r["S"]]),
                                              min(r["Hstar"]/r["S"] for r in rows if r["S"])))
print("  max final_err at Hcap = %.3e  (P1 needs < 0.5)" % max(r["final_err"] for r in d["rows"]))
print("  pieces with no H* in cap:", [(r["scale"],r["x0"],r["l"]) for r in d["rows"] if r["Hstar"] is None])
