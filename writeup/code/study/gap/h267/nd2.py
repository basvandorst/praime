"""Isolate the P2 failure: section 293's floor uses the MODEL count 2*sqrt(Y)/M; this run
compares, per Y, min_M[M + 2A/M] (model) with min_M[M + |ND(Y,M)|] (realised)."""
import json, math, random
import numpy as np
def both(Y, mcap):
    A = math.isqrt(Y)
    x = np.arange(1, A+1, dtype=np.int64); r = Y % x
    mn = np.minimum(r, x-r); div = mn == 0
    t = x.astype(np.float64)/np.where(div,1,mn); t[div]=np.inf; ts=np.sort(t)
    Ms = np.arange(1, mcap+1, dtype=np.int64)
    cnt = len(ts)-np.searchsorted(ts, Ms.astype(np.float64), side="right")
    real = float(np.min(Ms+cnt))
    model = float(np.min(Ms + 2.0*A/Ms))
    return real, model, float(np.min(Ms + 2.0*A/Ms + np.log(Ms)))
res={}
for scale,n,seed in [(10**8,200,11),(10**10,100,12),(10**12,30,13)]:
    random.seed(seed); rr=[]; mm=[]; ll=[]
    for _ in range(n):
        Y=random.randrange(scale,2*scale); f=2.0*2**0.5*Y**0.25
        a,b,c=both(Y,max(32,int(8*Y**0.25)))
        rr.append(a/f); mm.append(b/f); ll.append(c/f)
    res[str(scale)]=dict(n=n, realised_med=float(np.median(rr)), realised_min=min(rr),
        model_med=float(np.median(mm)), model_min=min(mm), model_log_med=float(np.median(ll)),
        realised_below_1=sum(1 for v in rr if v<1), model_below_1=sum(1 for v in mm if v<1))
    print(scale, "realised med %.4f min %.4f (<1: %d)"%(np.median(rr),min(rr),res[str(scale)]["realised_below_1"]),
          "| model med %.4f min %.4f (<1: %d)"%(np.median(mm),min(mm),res[str(scale)]["model_below_1"]),
          "| model+lnM med %.4f"%np.median(ll))
json.dump(res, open("nd_model.json","w"), indent=1)
