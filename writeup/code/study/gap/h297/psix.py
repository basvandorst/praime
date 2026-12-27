"""Is the lag-1 anticorrelation a property of psi_x in x, independent of the passage partition?"""
import sys, math, numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h294")
from runlib import block

def acf(v, h):
    a, b = v[:-h] - v.mean(), v[h:] - v.mean()
    return float((a*b).mean() / v.var())

rng = np.random.default_rng(294)
for exp in (9, 10):
    base = 10**exp
    Ys = [int(base + rng.integers(1, base//8)) for _ in range(6)]
    rows = []
    for Y in Ys:
        d = block(Y); psi = d['psi']
        # restrict to x inside narrow runs only, to match section 339's set
        nar_x = np.zeros(len(psi), bool)
        for s, e in zip(d['st'][d['narrow']], d['en'][d['narrow']]):
            nar_x[s:e+1] = True
        rows.append([acf(psi, h) for h in (1,2,3,5,10)]
                    + [acf(psi[nar_x], 1)]
                    + [float(psi.mean()), float(psi.std())])
    r = np.array(rows)
    m = r.mean(axis=0)
    print("exp=%d  psi_x autocorr  lag1 %+.4f  lag2 %+.4f  lag3 %+.4f  lag5 %+.4f  lag10 %+.4f"
          % (exp, m[0], m[1], m[2], m[3], m[4]))
    print("        (narrow-x only lag1 %+.4f)   mean psi %+.5f  sd %.4f  n_x=%d"
          % (m[5], m[6], m[7], d['X']))
