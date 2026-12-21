import sys,time
from s_decode4 import *
w,k,K0=kern(0.0)
def run(lo,hi,f,M,P=600,ridge=0.0):
    Om=f*math.pi
    if Om*(hi+2*M+10)>G[-1]: return None
    def Eh(x):
        T=Om*x; g=G[G<=T]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    dec={}; errs=tot=0; bad=[]
    Ec={}
    for c in range(lo|1,hi+1,2):
        xs=[c+2*i for i in range(M)]
        ms=np.arange(max(2,c-P),c+2*M+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m<c+2*M: fill[kk]=0.0            # the M unknowns of this step
            else: fill[kk]=1.0                     # unknown future, replaced by its mean
        r=[]
        for x in xs:
            if x not in Ec: Ec[x]=Eh(float(x))
            r.append(Ec[x]-(fill*R(float(x),ms)).sum())
        S=np.array([[R(float(x),float(m)) for m in xs] for x in xs])   # response of sample x to a unit step at m
        u=np.linalg.solve(S+ridge*np.eye(M),np.array(r))
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        v=u[0]; guess=v>0.5*math.log(c)
        dec[c]=math.log(c) if guess else 0.0; tot+=1
        if guess!=bool(SV[c]):
            errs+=1
            if len(bad)<4: bad.append(c)
    return errs,tot,bad
for lo,hi in ((1000,1600),(5000,5600)):
    for f in (0.5,0.4,0.333,0.25,0.2):
        out=[]
        for M,ridge in ((1,0),(2,0),(3,0),(4,0),(6,0.01),(10,0.02)):
            r=run(lo,hi,f,M,ridge=ridge); out.append("—" if r is None else f"{r[0]:3d}")
        print(f"{lo}-{hi} zeros to {f:.3f}πn | wrong out of 300, using 1,2,3,4,6,10 points: "+" ".join(out),flush=True)
