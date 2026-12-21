import sys,time,itertools
import s_mod24 as B
from s_mod24 import *
def run2(lo,hi,f,L_,step,U,mode,lam=0.03,P=1500):
    Om=f*math.pi
    if Om*(hi+10)>TOP: return None
    dec={}; errs=tot=0; cache={}; first=None
    combos=np.array(list(itertools.product((0,1),repeat=U)),dtype=float)
    def Eall(x):
        if x in cache: return cache[x]
        lx=math.log(x); T=Om*x; e={}
        for d in DS:
            g=ZS[d][ZS[d]<=T]
            v=(math.pi/Om)*((1 if d==1 else 0)-2*np.cos(g*lx).sum()/math.sqrt(x))
            for q in (2,3):
                m=q
                while m<x+P:
                    if m>x-P and CH[d][m%24]!=0: v-=CH[d][m%24]*math.log(q)*R(float(x),float(m),Om)
                    m*=q
            e[d]=v
        cache[x]={c:sum(CH[d][c]*e[d] for d in DS)/8 for c in CLASSES}
        return cache[x]
    for c in range(lo,hi+1):
        if math.gcd(c,6)!=1: continue
        cl=c%24; fut=[c+24*j for j in range(U)]
        xs=[c-step*i for i in range(1,L_+1)]
        m0=c-P-step*L_; m0+=(cl-m0)%24
        ms=np.arange(m0,c+P,24); fill=np.full(len(ms),3.0)
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m in fut: fill[kk]=0.0
        r=np.array([Eall(x)[cl]-(fill*R(float(x),ms.astype(float),Om)).sum() for x in xs])
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        Lc=math.log(c)
        if mode=="linear":
            mu=3*np.ones(U); u=mu+np.linalg.solve(S.T@S+lam*np.eye(U),S.T@(r-S@mu)); g=u[0]>0.5*Lc
        else:
            A=S*np.log(np.array(fut,dtype=float))[None,:]
            g=combos[np.argmin(((combos@A.T-r)**2).sum(axis=1))][0]==1
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        dec[c]=Lc if g else 0.0; tot+=1
        if g!=bool(SV[c]):
            errs+=1
            if first is None: first=c
    return errs,tot,first
for f in (0.0167,0.0143,0.0125,0.011,0.0095):
    out=[]
    for lo,hi in ((10000,10900),(30000,30900)):
        a=run2(lo,hi,f,16,6,6,"linear"); b=run2(lo,hi,f,16,6,8,"search"); c=run2(lo,hi,f,24,6,10,"search")
        out.append(f"{lo}-{hi}: linear {a[0]}/{a[1]}, search over 8 {b[0]}/{b[1]}, search over 10 with 24 samples {c[0]}/{c[1]}")
    print(f"mod 24, zeros to {f:.4f}πn | "+" | ".join(out),flush=True)
