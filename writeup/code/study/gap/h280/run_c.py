import sys, os, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from passlib import block_passages
SEED = 48244
rnd = random.Random(SEED + 7)
Yc = 10**10
lags = [0,1,2,5,10,20,50,100,200,500,1000,2000,5000]
base = [rnd.randrange(Yc, int(1.2*Yc)) for _ in range(8)]
series = {}
for b in base:
    vals = []
    for t in lags:
        d = block_passages(b + t, 1.0)
        nar = d['narrow']
        vals.append(float(d['B'][nar].sum()))
    series[b] = vals
V = np.array([series[b] for b in base])          # 8 x len(lags)
v0 = V[:, 0]
acf = {}
for i, t in enumerate(lags):
    if i == 0: continue
    x, y = v0, V[:, i]
    # paired correlation over the 8 base points, plus the normalised mean square difference
    num = float(np.mean((x - x.mean())*(y - y.mean())))
    den = math.sqrt(float(np.var(x))*float(np.var(y)))
    acf[t] = dict(corr=round(num/den, 4) if den > 0 else None,
                  rel_rms_diff=round(float(np.sqrt(np.mean((y-x)**2))/np.sqrt(np.mean(x**2))), 4))
Y13 = Yc**(1/3)
out = dict(seed=SEED, Yc=Yc, nbase=len(base), lags=lags, Y13=round(Y13,1),
           admissible_H=round(0.35*Y13,1),
           C_nar_values={str(b): [round(z,3) for z in series[b]] for b in base},
           sd_across_Y=round(float(np.std(v0, ddof=1)),3), mean_abs=round(float(np.mean(np.abs(v0))),3),
           acf=acf)
json.dump(out, open('run_c.json','w'), indent=1)
print(json.dumps({k: out[k] for k in ('Y13','admissible_H','sd_across_Y','mean_abs','acf')}, indent=1))
