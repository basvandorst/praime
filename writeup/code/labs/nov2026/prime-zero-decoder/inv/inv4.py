import numpy as np,sys,time
from inv3 import run
for X in [30,100,300,1000]:
    out='X=%-5d'%X
    for r in [2.0,1.6,1.3,1.15,1.0,0.9]:
        T=2*np.pi*(X/r)**2
        if T>1.1e6 or T<300:continue
        e0,e1,cnt,res=run(T,X);out+='  ratio %.2f (T=%.0f): max %.1e'%(r,T,e1.max())
    print(out,flush=True)
