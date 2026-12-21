import mpmath as mp, numpy as np, math, time
from s_decode4 import *
mp.mp.dps=20
T=1700.0; g=G[G<=T]; t0=time.time()
CC=np.array([complex(1/mp.zeta(mp.mpc(0.5,x),derivative=1)) for x in g]); GG=g
print(f"{len(g)} coefficients 1/zeta'(rho) in {time.time()-t0:.0f}s, largest {np.abs(CC).max():.2f}",flush=True)
w,k,K0=kern(0.0)
MU={}
def mu(n):
    if n in MU: return MU[n]
    m=n; r=1
    for q in PR:
        q=int(q)
        if q*q>m: break
        if m%q==0:
            m//=q
            if m%q==0: r=0; break
            r=-r
    if r!=0 and m>1: r=-r
    MU[n]=r; return r
def R(x,m,Om): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
def E(x,Om):
    Tt=Om*x; m=GG<=Tt
    return (math.pi/Om)*2*np.real((CC[m]*np.exp(1j*GG[m]*math.log(x))).sum())/math.sqrt(x)
def check(Om,x0):
    ms=np.arange(1,400000,dtype=float); L=np.array([mu(int(m)) for m in ms])
    return [round(E(x,Om)-(L*R(x,ms,Om)).sum(),3) for x in (x0,x0+0.5,x0+7)]
def run(lo,hi,f,L_=16,U=6,lam=0.03,P=600):
    Om=f*math.pi
    if Om*(hi+10)>GG[-1]: return None
    dec={}; errs=tot=0; Ec={}; first=None
    for c in range(lo|1,hi+1,2):
        fut=[c+2*j for j in range(U)]; xs=[c-d for d in range(1,L_+1)]
        ms=np.arange(max(1,c-P-L_),c+P); fill=np.zeros(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else mu(m)
            elif m%2==0:
                h=m//2
                fill[kk]=0.0 if h%2==0 else (-(dec[h] if h in dec else mu(h)) if h<c else 0.0)
        r=[]
        for x in xs:
            if x not in Ec: Ec[x]=E(float(x),Om)
            r.append(Ec[x]-(fill*R(float(x),ms.astype(float),Om)).sum())
        S=np.array([[R(float(x),float(m),Om) for m in fut] for x in xs])
        u=np.linalg.solve(S.T@S+lam*np.eye(U),S.T@np.array(r))
        gval=int(np.clip(round(u[0]),-1,1)); dec[c]=gval; tot+=1
        if gval!=mu(c):
            errs+=1
            if first is None: first=c
    return errs,tot,first
print("model check near 1500 at band 0.25π:",check(0.25*math.pi,1500.0),flush=True)
for f in (0.5,0.333,0.25,0.2):
    out=[]
    for lo,hi in ((300,1050),(1500,2100)):
        r_=run(lo,hi,f); out.append(f"{lo}-{hi}: "+("needs higher zeros" if r_ is None else f"{r_[0]}/{r_[1]} wrong"+(f" (first {r_[2]})" if r_[2] else "")))
    print(f"Möbius μ(n) on the odd n from zeros up to {f:.3f}πn | "+" | ".join(out),flush=True)
