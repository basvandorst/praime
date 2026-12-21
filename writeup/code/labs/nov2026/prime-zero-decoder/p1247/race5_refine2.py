import numpy as np, math, json
import race5_scan as R5
from race5 import DIG
cand={}
for fn in ("far2_a.json","far2_b.json"):
    for k,v in json.load(open(fn)).items(): cand.setdefault(int(k),[]).extend(v)
for target,lst in cand.items():
    best=None
    for a,b in sorted(lst):
        Ls=np.arange(a-0.004,b+0.004,2e-6); D=R5.dev_grid(Ls,K=3)
        order=np.argsort(-D,axis=1); code=(np.array(DIG)[order]*np.array([1000,100,10,1])).sum(axis=1)
        srt=-np.sort(-D,axis=1); margin=np.min(srt[:,:-1]-srt[:,1:],axis=1)
        idx=np.nonzero(code==target)[0]
        if not len(idx): print(f"{target}: coarse stretch at ln x {a:.4f} disappears with all zeros"); continue
        runs=np.split(idx,np.nonzero(np.diff(idx)>1)[0]+1); r=max(runs,key=lambda r:margin[r].max()); k=r[np.argmax(margin[r])]
        e=Ls[r[0]]/math.log(10)
        print(f"{target}: ln x {Ls[r[0]]:.5f}-{Ls[r[-1]]:.5f} (x ≈ {10**(e-math.floor(e)):.3f}e{math.floor(e)}), factor {math.exp(Ls[r[-1]]-Ls[r[0]]):.5f}, margin {margin[k]:.3f}",flush=True)
        if margin[k]>0.045 and best is None: best=True; print(f"   ^ first with margin above 0.045 for {target}")
