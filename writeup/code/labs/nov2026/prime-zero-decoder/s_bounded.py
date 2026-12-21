import sys,time
import numpy as np, math
from scipy.optimize import lsq_linear
from s_scale import lam_window, k
def run(n0,width,f,mode,L_=16,U=6,lam=0.03,correct=False):
    Om=f*math.pi; cell=math.pi/Om; P=int(max(600,40*cell)); W=30*P
    a=max(2,n0-W); b=n0+width+W; LAM=lam_window(a,b); MS=np.arange(a,b,dtype=np.float64)
    Ec={}
    def E(x):
        if x not in Ec: Ec[x]=float((LAM*np.sqrt(x/MS)*k(Om*x*np.log(MS/x))).sum())
        return Ec[x]
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0
    def value(c,dd):
        xs=[c-d for d in range(1,L_+1)]; fut=[c+2*j for j in range(U)]; last=fut[-1]
        ms=np.arange(max(a,c-P-L_),last+P); fill=np.ones(len(ms)); fill[ms%2==0]=0.0
        past=ms<c; fill[past]=LAM[ms[past]-a]
        for m in ms[past]:
            if int(m) in dd: fill[int(m)-ms[0]]=dd[int(m)]
        fill[(ms>=c)&(ms<=last)&(ms%2==1)]=0.0
        r=np.array([E(float(x))-(fill*R(float(x),ms.astype(float))).sum() for x in xs])
        S=np.array([[R(float(x),float(m)) for m in fut] for x in xs]); L=math.log(c)
        if mode=="ridge":
            mu=2*np.ones(U); u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(r-S@mu)); return u[0]/L
        # bounded: unknowns in [0, ln m], ridge towards the mean 2 through augmented rows
        A=np.vstack([S,math.sqrt(lam)*np.eye(U)]); bb=np.concatenate([r,math.sqrt(lam)*2*np.ones(U)])
        res=lsq_linear(A,bb,bounds=(np.zeros(U),np.log(np.array(fut,dtype=float))))
        return res.x[0]/L
    for c in range(n0|1,n0+width,2):
        truth=LAM[c-a]; L=math.log(c)
        if truth>0 and abs(truth-L)>1e-9: dec[c]=truth; continue
        q=value(c,dec); g=q>0.5
        if correct and abs(q-0.5)<0.2:
            def bad(v):
                d=dict(dec); d[c]=v; bsum=0.0
                for j in range(1,11):
                    cc=c+2*j; t2=LAM[cc-a]
                    if t2>0 and abs(t2-math.log(cc))>1e-9: d[cc]=t2; continue
                    q2=value(cc,d); bsum+=min(abs(q2),abs(q2-1))**2; d[cc]=math.log(cc) if q2>0.5 else 0.0
                return bsum
            g=bad(L)<bad(0.0)
        dec[c]=L if g else 0.0; tot+=1
        if g!=(truth>0): errs+=1
    return errs,tot
for n0 in (5000,100000000):
    for U,L_ in ((6,16),(12,32)):
        out=[]
        for f in (0.143,0.125,0.111,0.1,0.083):
            a1=run(n0,400,f,"ridge",L_=L_,U=U); b1=run(n0,400,f,"bounded",L_=L_,U=U); c1=run(n0,400,f,"bounded",L_=L_,U=U,correct=True)
            out.append(f"{f:.3f}: {a1[0]}|{b1[0]}|{c1[0]}")
        print(f"n ≈ {n0:.0e}, {L_} samples, {U} unknowns: errors of 200 ridge|bounded|bounded+self-correct  "+"   ".join(out),flush=True)
