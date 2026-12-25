import json, math, numpy as np
files = {'h120 1e7 (200)': '/home/bas/praime/writeup/code/study/gap/h120/hullmodel_10000000.json',
         'h120 1e8 (80)': '/home/bas/praime/writeup/code/study/gap/h120/hullmodel_100000000.json',
         'h120 1e8 n20': '/home/bas/praime/writeup/code/study/gap/h120/hullmodel_100000000_n20.json',
         'h120 1e9 n20': '/home/bas/praime/writeup/code/study/gap/h120/hullmodel_1000000000_n20.json',
         'h128 fresh 1e8 (40)': 'hm_fresh_100000000.json'}
def slope(a, b):
    A = np.vstack([a, np.ones_like(a)]).T; coef, *_ = np.linalg.lstsq(A, b, rcond=None)
    resid = b - A @ coef; se = math.sqrt(resid.var(ddof=2) / ((a - a.mean())**2).sum()); return coef[0], se
num = den = 0
for k, f in files.items():
    rows = json.load(open(f))['rows']
    P = np.array([r['P_pure'] for r in rows]); M = np.array([r['Mix'] for r in rows]); V = np.array([r['V'] for r in rows], float)
    s, se = slope(P, M); c = np.corrcoef(P, V)[0, 1]
    print(f"{k:22s} n={len(rows):3d} slope={s:+.3f} +- {se:.3f}  corr(P,V)={c:+.3f}  share={c*c:.3f}")
    num += s / se**2; den += 1 / se**2
print("pooled slope %.3f +- %.3f" % (num/den, den**-0.5))
