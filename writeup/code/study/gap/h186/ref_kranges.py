# loop 1140: passage sums by k-range at Y=1e10, X=Y^0.5 and Y^0.48 (first 60000 pts if larger)
import numpy as np, json, math, sys
def run(Y,e,cap=60000):
    X=int(round(Y**e)); xs=np.arange(X+1,min(2*X,X+cap)+1,dtype=np.int64)
    xf=xs.astype(np.float64); gam=Y/xf**3; bp=(Y % (xs*xs))/(xf*xf)
    W=int(1.145*gam.min()**(-1/3))+2
    best=np.full(len(xs),np.inf); kst=np.zeros(len(xs),dtype=np.int64)
    for k in range(1,W+1):
        v=k*k*gam+np.abs(k*bp-np.round(k*bp)); m=v<best; best[m]=v[m]; kst[m]=k
    a=1-best; u=(Y % xs)/xf - a; psi=(u-np.floor(u))-0.5   # psi(Y/x - a), using {Y/x} exact
    tilt=psi
    # passage label: (k, round(k*bp) mod k, n)
    j=np.mod(np.round(kst*bp).astype(np.int64),kst); n=np.round(Y/xf**2 - j/kst).astype(np.int64)
    key=kst*10**12+n*10**6+j
    gc=Y/(1.5*X)**3; k1=0.44*gc**(-1/6); K0=1.14*gc**(-1/3); kmid=K0**0.75
    out={}
    for name,mask in [("resolved k<=k1",kst<=k1),("mid k1<k<=K0^(3/4)",(kst>k1)&(kst<=kmid)),("top k>K0^(3/4)",kst>kmid)]:
        keys,inv=np.unique(key[mask],return_inverse=True); B=np.bincount(inv,weights=tilt[mask])
        out[name]=dict(npass=int(len(keys)),net=float(B.sum()),sumabs=float(np.abs(B).sum()),rms=float(np.sqrt((B**2).mean())) if len(B) else 0.0,maxabs=float(np.abs(B).max()) if len(B) else 0.0,npoints=int(mask.sum()))
    out["params"]=dict(Y=Y,X=X,npts=int(len(xs)),k1=k1,K0=K0,kmid=kmid,mu_block=0.48*Y**(1/3)*len(xs)/X/math.log(2)*math.log(1+len(xs)/X) if len(xs)<X else 0.48*Y**(1/3))
    return out
res={f"{e}":run(10**10,e) for e in (0.5,0.48)}
print(json.dumps(res,indent=1)); json.dump(res,open('/tmp/claude-1000/s/369893850648/scratchpad/gapH186/ref_kranges.json','w'),indent=1)
