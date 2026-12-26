import sys, math, json, numpy as np
from common import *
CP=0.692543094; out={}
for Y0 in (10**8, 10**10, 10**12):
    tab = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
    Q, Pp, Nn, F, M, kap = (tab[k] for k in ("Q","Pp","Nn","F","M","kap"))
    G = F - kap[:, None]*M; G -= G.mean(1, keepdims=True); sup = np.abs(G).max(1)
    lam = 2*Nn**1.5/math.sqrt(Y0+1); sel8 = lam < 8   # common cutoff
    sup = sup*sel8
    r = {}
    for name, thr in (("q>Y^(1/9)", Y0**(1/9)), ("q>Y^(1/18)", Y0**(1/18)), ("q>2.25Y^(1/18)", 2.25*Y0**(1/18)), ("q>Y^0.077", Y0**0.077)):
        r[name] = float(sup[Q > thr].sum()/sup.sum())
    r['trivial/mu'] = float(sup.sum()/(CP*Y0**(1/3)*(0.5-BETA)*math.log(Y0)))
    out[str(Y0)] = r; print(Y0, {k: round(v,3) for k,v in r.items()})
json.dump(out, open("qshare.json","w"), indent=1)
