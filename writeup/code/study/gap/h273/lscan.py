"""Is the ell-range the factor? Refit each tiling with a rising lower cut on ell."""
import json, math, glob
import numpy as np
def fit(l, M):
    ok = M > 0
    x, y = np.log(l[ok]), np.log(M[ok]); n = len(x)
    if n < 6: return None
    b, a = np.polyfit(x, y, 1); res = y - (a + b*x)
    se = math.sqrt((res@res/(n-2)) / ((x-x.mean())@(x-x.mean())))
    return b, se, n
for f in sorted(glob.glob("tile_*.json")) + sorted(glob.glob("samp_*.json")):
    d = json.load(open(f)); rows = d["rows"]
    print(f"\n-- {f} (Y={d['Y']:.0e})")
    for lmin in (2, 6, 12, 20, 40, 80):
        r = [q for q in rows if q["ell"] >= lmin]
        if len(r) < 6: continue
        l = np.array([q["ell"] for q in r], float)
        M = np.array([q["M_st_6l"] for q in r], float)
        fr = fit(l, M)
        med = np.median(M[M>0]/l[M>0])
        if fr: print(f"   ell>={lmin:<3} n={fr[2]:<4} slope {fr[0]:+.4f} +- {fr[1]:.4f}   median M/ell = {med:.4f}")
    # median M/ell by ell-octave: where does the small-ell lift live?
    l = np.array([q["ell"] for q in rows], float); M = np.array([q["M_st_6l"] for q in rows], float)
    print("   median M/ell by octave:", end=" ")
    e = 2
    while e <= l.max():
        s = (l >= e) & (l < 2*e) & (M > 0)
        if s.sum() >= 3: print(f"[{e},{2*e}) {np.median(M[s]/l[s]):.3f} (n={s.sum()})", end="  ")
        e *= 2
    print()
