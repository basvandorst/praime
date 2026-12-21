import numpy as np, math, sys, time
import race5_scan as R5
from race5 import DIG
u0,u1,du,cut=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4])
Z1f,Z2f=R5.Z1,R5.Z2
R5.Z1=Z1f[np.abs(Z1f)<=cut]; R5.Z2=Z2f[Z2f<=cut]
Ls=np.arange(u0,u1,du); t0=time.time(); D=R5.dev_grid(Ls,K=2)
order=np.argsort(-D,axis=1); code=(np.array(DIG)[order]*np.array([1000,100,10,1])).sum(axis=1)
srt=-np.sort(-D,axis=1); margin=np.min(srt[:,:-1]-srt[:,1:],axis=1)
print(f"ln x from {u0} to {u1} step {du}, zeros to {cut:.0f}: {len(Ls)} points in {time.time()-t0:.0f}s",flush=True)
for target in (1793,9713,1937,1973,9173):
    idx=np.nonzero(code==target)[0]
    if not len(idx): print(target,"none"); continue
    runs=np.split(idx,np.nonzero(np.diff(idx)>1)[0]+1)
    good=[r for r in runs if margin[r].max()>0.08][:4]
    print(target,f"{len(runs)} stretches; first at ln x = {Ls[runs[0][0]]:.4f}; with margin > 0.08: "+"; ".join(f"ln x {Ls[r[0]]:.4f}-{Ls[r[-1]]:.4f} (10^{Ls[r[0]]/math.log(10):.2f}, margin {margin[r].max():.2f})" for r in good),flush=True)
