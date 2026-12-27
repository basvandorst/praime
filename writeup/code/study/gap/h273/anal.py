"""h273 analysis: slopes with standard errors, three statistics, two designs."""
import json, glob, math
import numpy as np

def load(f):
    d = json.load(open(f)); return d["Y"], d["mode"], d["rows"]

def fit(l, M):
    """OLS slope of log M on log l, with the slope's standard error."""
    ok = (M > 0) & (l > 0)
    x, y = np.log(l[ok]), np.log(M[ok])
    n = len(x)
    if n < 5: return None
    b, a = np.polyfit(x, y, 1)
    res = y - (a + b * x)
    s2 = res @ res / (n - 2)
    se = math.sqrt(s2 / ((x - x.mean()) @ (x - x.mean())))
    return b, se, n, int((~ok).sum()), float(np.exp(a))

def cell(rows, key, lmin=0, lmax=10**9, drop_div=False):
    r = [q for q in rows if lmin <= q["ell"] <= lmax and not (drop_div and q["x0_div"])]
    l = np.array([q["ell"] for q in r], float)
    M = np.array([q[key] for q in r], float)
    return l, M

FILES = sorted(glob.glob("*_1e*.json"))
data = {}
print("=== slopes of log M on log ell (slope, SE, n, censored, prefactor) ===")
for f in FILES:
    Y, mode, rows = load(f); data[f] = (Y, mode, rows)
    print(f"\n-- {f}  Y={Y:.0e} mode={mode}  pieces={len(rows)} "
          f"ell {min(q['ell'] for q in rows)}..{max(q['ell'] for q in rows)}")
    for key in ("M_first", "M_st_6l", "M_st_20000"):
        l, M = cell(rows, key)
        r = fit(l, M)
        med = np.median(M[M > 0] / l[M > 0])
        if r: print(f"   {key:<12} slope {r[0]:+.4f} +- {r[1]:.4f}  n={r[2]:<4} cens={r[3]:<3}"
                    f" pref={r[4]:.4f}   median M/ell = {med:.4f}")

print("\n=== P1: cap 20000 vs cap 6*ell on the SAME pieces ===")
for f in FILES:
    Y, mode, rows = load(f)
    a = fit(*cell(rows, "M_st_6l")); b = fit(*cell(rows, "M_st_20000"))
    if a and b:
        n_diff = sum(1 for q in rows if q["M_st_6l"] != q["M_st_20000"])
        print(f"   {f:<18} 6l {a[0]:+.4f}+-{a[1]:.4f}   20000 {b[0]:+.4f}+-{b[1]:.4f}   "
              f"diff {b[0]-a[0]:+.4f}  (pieces where they differ: {n_diff}/{len(rows)})")

print("\n=== P3/P5: pooled across scales, 286's own design (random sample in its windows) ===")
pool = []
for f in FILES:
    Y, mode, rows = load(f)
    if mode == "samp": pool += rows
for key in ("M_st_20000", "M_st_6l", "M_first"):
    l, M = cell(pool, key); r = fit(l, M)
    print(f"   pooled {key:<12} slope {r[0]:+.4f} +- {r[1]:.4f}  n={r[2]}  pref={r[4]:.4f}")
ws = []
for f in FILES:
    Y, mode, rows = load(f)
    if mode == "samp":
        r = fit(*cell(rows, "M_st_20000")); ws.append(r[0])
        print(f"   within-scale {f:<18} slope {r[0]:+.4f} +- {r[1]:.4f}")
print(f"   mean of within-scale slopes = {np.mean(ws):+.4f}   pooled = "
      f"{fit(*cell(pool,'M_st_20000'))[0]:+.4f}")

print("\n=== P2: tiling vs sample, matched criterion (6l) and matched ell-range ===")
for Y in (10**8, 10**10):
    t = [r for f,(YY,m,r) in data.items() if YY==Y and m=="tile"]
    s = [r for f,(YY,m,r) in data.items() if YY==Y and m=="samp"]
    if not t or not s: continue
    t, s = t[0], s[0]
    lo = max(min(q["ell"] for q in s), min(q["ell"] for q in t))
    hi = min(max(q["ell"] for q in s), max(q["ell"] for q in t))
    a = fit(*cell(t, "M_st_6l", lo, hi)); b = fit(*cell(s, "M_st_6l", lo, hi))
    if a and b:
        comb = math.hypot(a[1], b[1])
        print(f"   Y={Y:.0e} ell in [{lo},{hi}]: tiling {a[0]:+.4f}+-{a[1]:.4f} (n={a[2]})  "
              f"sample {b[0]:+.4f}+-{b[1]:.4f} (n={b[2]})  diff {a[0]-b[0]:+.4f}  2*combSE={2*comb:.4f}")

print("\n=== P9: drop divisor-aligned x0 (tilings) ===")
for f in FILES:
    Y, mode, rows = load(f)
    if mode != "tile": continue
    a = fit(*cell(rows, "M_st_6l")); b = fit(*cell(rows, "M_st_6l", drop_div=True))
    nd = sum(1 for q in rows if q["x0_div"])
    print(f"   {f:<18} all {a[0]:+.4f}+-{a[1]:.4f}   no-div {b[0]:+.4f}+-{b[1]:.4f}  "
          f"diff {b[0]-a[0]:+.4f}   divisor-aligned pieces {nd}")

print("\n=== tails and integer points ===")
for f in FILES:
    Y, mode, rows = load(f)
    M = np.array([q["M_st_6l"] for q in rows], float); M = M[M > 0]
    l = np.array([q["ell"] for q in rows], float)
    print(f"   {f:<18} max/median M_st_6l = {M.max()/np.median(M):7.1f}   "
          f"pieces with n_int>0: {sum(1 for q in rows if q['n_int']>0)}   "
          f"censored(6l) {sum(1 for q in rows if q['M_st_6l']<0)}  "
          f"censored(20k) {sum(1 for q in rows if q['M_st_20000']<0)}")
