import numpy as np, math, sys
import race5_scan as R5
from race5 import DIG
def look(name,u0,u1,du,target):
    Ls=np.arange(u0,u1,du); D=R5.dev_grid(Ls,K=4)
    order=np.argsort(-D,axis=1); code=(np.array(DIG)[order]*np.array([1000,100,10,1])).sum(axis=1)
    srt=-np.sort(-D,axis=1); margin=np.min(srt[:,:-1]-srt[:,1:],axis=1)
    idx=np.nonzero(code==target)[0]
    if not len(idx): print(f"{name}: ordering {target} does NOT occur in ln x [{u0}, {u1}] with all zeros to {max(np.abs(R5.Z1).max(),R5.Z2.max()):.0f}; orderings seen: {sorted(set(code.tolist()))}"); return
    runs=np.split(idx,np.nonzero(np.diff(idx)>1)[0]+1)
    for r in runs[:3]:
        k=r[np.argmax(margin[r])]
        print(f"{name}: {target} for ln x in [{Ls[r[0]]:.5f}, {Ls[r[-1]]:.5f}] = x from {math.exp(Ls[r[0]]-math.floor(Ls[r[0]]/math.log(10))*math.log(10)):.4f}e{math.floor(Ls[r[0]]/math.log(10))} lasting a factor {math.exp(Ls[r[-1]]-Ls[r[0]]):.5f}; best margin {margin[k]:.3f}; deviations (1,3,7,9) there {np.round(D[k],3)}")
look("1793 near 3.2e17",math.log(3.2e17),math.log(3.26e17),2e-6,1793)
look("1793 near 3.8e21",math.log(3.80e21),math.log(3.85e21),2e-6,1793)
look("9713 near 5.5e30",math.log(5.44e30),math.log(5.51e30),2e-6,9713)
look("1937",171.60,171.70,2e-6,1937)
look("1973",209.40,209.50,2e-6,1973)
look("9173",209.40,209.50,2e-6,9173)
