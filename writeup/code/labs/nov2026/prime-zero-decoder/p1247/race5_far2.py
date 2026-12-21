import numpy as np, math, sys, time, json
import race5_scan as R5
from race5 import DIG
u0,u1,du,cut=float(sys.argv[1]),float(sys.argv[2]),float(sys.argv[3]),float(sys.argv[4])
R5.Z1=R5.Z1[np.abs(R5.Z1)<=cut]; R5.Z2=R5.Z2[R5.Z2<=cut]
Ls=np.arange(u0,u1,du); D=R5.dev_grid(Ls,K=2)
order=np.argsort(-D,axis=1); code=(np.array(DIG)[order]*np.array([1000,100,10,1])).sum(axis=1)
out={}
for target in (1937,1973,9173):
    idx=np.nonzero(code==target)[0]
    runs=np.split(idx,np.nonzero(np.diff(idx)>1)[0]+1) if len(idx) else []
    out[target]=[(float(Ls[r[0]]),float(Ls[r[-1]])) for r in runs]
json.dump(out,open(sys.argv[5],"w"))
