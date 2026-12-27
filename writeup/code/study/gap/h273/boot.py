"""Are the nominal OLS SEs trustworthy here? Bootstrap the slope; locate the tail's cause."""
import json, math, glob
import numpy as np
rng = np.random.default_rng(31415)
def ols(x, y):
    b, a = np.polyfit(x, y, 1); res = y - (a + b*x)
    se = math.sqrt((res@res/(len(x)-2))/((x-x.mean())@(x-x.mean())))
    return b, se
for f in ("tile_1e10.json", "tile_rand.json", "tile_1e8.json"):
    d = json.load(open(f)); rows = [q for q in d["rows"] if q["ell"] >= 12 and q["M_st_6l"] > 0]
    x = np.log([q["ell"] for q in rows]); y = np.log([q["M_st_6l"] for q in rows])
    b, se = ols(x, y)
    bs = []
    for _ in range(4000):
        i = rng.integers(0, len(x), len(x))
        if len(np.unique(x[i])) < 3: continue
        bs.append(np.polyfit(x[i], y[i], 1)[0])
    bs = np.array(bs)
    print(f"{f:<16} n={len(rows):<4} slope {b:+.4f}  nominal SE {se:.4f}   "
          f"bootstrap SE {bs.std():.4f}  (ratio {bs.std()/se:.2f})   "
          f"95% CI [{np.percentile(bs,2.5):+.3f}, {np.percentile(bs,97.5):+.3f}]")
    # residual non-normality
    res = y - np.polyval(np.polyfit(x, y, 1), x)
    print(f"{'':<16} residual sd {res.std():.3f}  skew {((res-res.mean())**3).mean()/res.std()**3:+.2f}"
          f"  kurtosis {((res-res.mean())**4).mean()/res.std()**4:.2f} (3 = normal)")
print("\n=== what drives the tail: exact divisors or near-divisors? ===")
for f in ("tile_1e10.json", "tile_rand.json"):
    d = json.load(open(f)); rows = d["rows"]
    M = np.array([q["M_st_6l"] for q in rows], float)
    l = np.array([q["ell"] for q in rows], float)
    mn = np.array([q["min_norm"] for q in rows], float)
    ok = M > 0
    ratio = (M/l)[ok]
    top = np.argsort(ratio)[-5:]
    idx = np.nonzero(ok)[0][top]
    print(f" {f}: Y={d['Y']}, top 5 pieces by M/ell:")
    for i in idx:
        q = rows[i]
        print(f"    x0={q['x0']:<7} ell={q['ell']:<5} M={q['M_st_6l']:<6} M/ell={q['M_st_6l']/q['ell']:7.2f}"
              f"  min||P||={q['min_norm']:.3e}  ell*min||P||={q['ell']*q['min_norm']:.4f}"
              f"  n_int={q['n_int']} x0|Y={q['x0_div']}")
    print(f"    corr(log M/ell, log 1/min||P||) = "
          f"{np.corrcoef(np.log(ratio), np.log(1/mn[ok]))[0,1]:+.3f}")
