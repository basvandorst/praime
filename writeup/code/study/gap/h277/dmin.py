"""Mechanism: H* against the closest approach d_min of r_t to a window edge."""
import sys, os, json, math, statistics as st
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from core import piece_params, residues
d = json.load(open("route1_main.json"))
out=[]
for r0 in d["rows"]:
    Y,x0,l,D,W = r0["Y"],r0["x0"],r0["l"],r0["D"],r0["W"]
    r = residues(Y,x0,l,D)
    # window edges: 0, W (lower window [0,W]); D-W, D-1 (upper). distance to an edge, exact ints
    dm = min(min(abs(v-W), abs(v-(D-W)), v, abs(D-1-v)) for v in r)
    out.append((r0["scale"],x0,l,D,r0["Hstar"],dm,r0["delta"],r0["S"]))
print("%-7s %6s %4s %5s %12s %10s" % ("scale","x0","l","H*","d_min","D/(pi d_min)"))
rows=[]
for s,x0,l,D,H,dm,de,S in sorted(out,key=lambda z:-(z[4] or 10**9)):
    pred = D/(math.pi*dm) if dm>0 else float('inf')
    rows.append((H,pred,l,dm,D))
    if H is None or H>2000 or len(rows)<=6:
        print("%-7s %6d %4d %5s %12d %10.1f" % (s,x0,l,str(H),dm,pred))
ok=[(H,p,l) for H,p,l,dm,D in rows if H]
print("\nmedian H*/(D/(pi d_min)) = %.4f  (n=%d)" % (st.median([H/p for H,p,l in ok]), len(ok)))
print("Spearman-ish: corr(log H*, log pred) = %.4f"
      % float(np.corrcoef(np.log([H for H,p,l in ok]), np.log([p for H,p,l in ok]))[0,1]))
print("corr(log H*, log l) = %.4f" % float(np.corrcoef(np.log([H for H,p,l in ok]), np.log([l for H,p,l in ok]))[0,1]))
# d_min scaling: for l points uniform in [0,D), E[d_min] ~ D/(4l)
print("median d_min*l/D = %.4f  (uniform-model prediction 0.25)"
      % st.median([dm*l/D for H,p,l,dm,D in rows]))
