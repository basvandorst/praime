import sys,time
import numpy as np, math, gmpy2
from scipy.optimize import milp, LinearConstraint, Bounds
from s_scale import lam_window, k
def run(n0,width,f,J=30,lead=24,decay=0.08,norm="l1"):
    Om=f*math.pi; cell=math.pi/Om; P=int(max(600,40*cell)); W=30*P
    a=max(2,n0-W); b=n0+width+W; LAM=lam_window(a,b); MS=np.arange(a,b,dtype=np.float64)
    def E(x): return float((LAM*np.sqrt(x/MS)*k(Om*x*np.log(MS/x))).sum())
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; Ec={}; t0=time.time()
    for c in range(n0|1,n0+width,2):
        truth=LAM[c-a]; L=math.log(c)
        fut=[c+2*j for j in range(J)]; last=fut[-1]; xs=np.arange(c-lead,last+0.01,1.0)
        ms=np.arange(max(a,c-P-lead),last+P); fill=np.ones(len(ms)); fill[ms%2==0]=0.0
        past=ms<c; fill[past]=LAM[ms[past]-a]
        for m in ms[past]:
            if int(m) in dec: fill[int(m)-ms[0]]=dec[int(m)]
        fill[(ms>=c)&(ms<=last)&(ms%2==1)]=0.0
        r=[]
        for x in xs:
            if x not in Ec: Ec[x]=E(float(x))
            r.append(Ec[x]-(fill*R(float(x),ms.astype(float))).sum())
        r=np.array(r); A=np.array([[math.log(m)*R(float(x),float(m)) for m in fut] for x in xs]); n=len(xs)
        wt=np.exp(-decay*np.maximum(0,xs-c))
        # minimise sum w_i t_i  subject to  -t <= A b - r <= t,  b binary
        cvec=np.concatenate([np.zeros(J),wt])
        Aub=np.block([[A,-np.eye(n)],[-A,-np.eye(n)]]); bub=np.concatenate([r,-r])
        res=milp(cvec,constraints=LinearConstraint(Aub,-np.inf,bub),integrality=np.concatenate([np.ones(J),np.zeros(n)]),bounds=Bounds(np.zeros(J+n),np.concatenate([np.ones(J),np.full(n,np.inf)])),options={"time_limit":5})
        g=bool(res.x is not None and res.x[0]>0.5)
        if truth>0 and abs(truth-L)>1e-9: dec[c]=truth; continue
        dec[c]=L if g else 0.0; tot+=1
        if g!=(truth>0): errs+=1
    return errs,tot,time.time()-t0
if __name__=="__main__":
    n0=int(float(sys.argv[1])); J=int(sys.argv[2])
    out=[]
    for f in (0.143,0.125,0.111,0.1,0.083,0.0667):
        r=run(n0,400,f,J=J); out.append(f"{f:.3f}: {r[0]}/{r[1]} [{r[2]:.0f}s]")
        print(f"n ≈ {n0:.0e}, exact program over {J} on/off unknowns, band/πn → errors:  "+"   ".join(out),flush=True)
