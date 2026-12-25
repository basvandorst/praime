# consecutive Y: V(Y) for 2000 consecutive integers at Y0; unit-step differences, random-walk variance of increments
import numpy as np, json, sys
exec(open('tails.py').read().split('Y0 = int')[0])
out={}
for Y0 in (10**8, 10**9, 10**10):
    n=2000; V=np.array([hull_V(Y0+i) for i in range(n)],float)
    d=np.diff(V); T=Y0**(1/6)
    hist={int(k):int((d==k).sum()) for k in range(int(d.min()),int(d.max())+1)}
    inc={}
    for k in (1,3,10,30,100,300,1000):
        dk=V[k:]-V[:-k]; inc[k]=[float(dk.mean()),float(dk.var()),float(np.abs(dk).max())]
    out[Y0]=dict(mean=float(V.mean()),sd=float(V.std()),T=T,sd_over_T=float(V.std()/T),
        dmax=int(np.abs(d).max()),dmean=float(d.mean()),dsd=float(d.std()),hist=hist,
        frac_zero=float((d==0).mean()),inc=inc)
    print(Y0, json.dumps(out[Y0]))
json.dump(out,open('diffs.json','w'))
