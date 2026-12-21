import sys,time,itertools
from scipy.optimize import lsq_linear
from s_decode4 import *
w,k,K0=kern(0.0)
def run(lo,hi,f,J,mode,lead=24,decay=0.25,P=500,rounds=1):
    Om=f*math.pi
    if Om*(hi+2*J+10)>G[-1]: return None
    def Eh(x):
        T=Om*x; g=G[G<=T]
        return (K0/Om)*(1-2*np.cos(g*math.log(x)).sum()/math.sqrt(x))
    def R(x,m): return np.sqrt(x/m)*k(Om*x*np.log(m/x))
    combos=np.array(list(itertools.product((0,1),repeat=min(J,12))),dtype=float) if mode=="search" else None
    dec={}; errs=tot=0; Ec={}; bad=[]
    for c in range(lo|1,hi+1,2):
        win=[c+2*i for i in range(J)]
        S=np.arange(max(3,c-lead),win[-1]+0.01,1.0)
        ms=np.arange(max(2,c-P),win[-1]+P); fill=np.ones(len(ms))
        for kk,m in enumerate(ms):
            m=int(m)
            if m<c: fill[kk]=dec[m] if m in dec else lam_true(m)
            elif m%2==0: fill[kk]=math.log(2) if (m&(m-1))==0 else 0.0
            elif m<=win[-1]: fill[kk]=0.0
        for x in S:
            if x not in Ec: Ec[x]=Eh(float(x))
        base=np.array([Ec[x]-(fill*R(float(x),ms)).sum() for x in S])
        A=np.array([[math.log(cj)*R(float(x),float(cj)) for cj in win] for x in S])   # samples x unknowns (unknown in units of ln c)
        sw=np.sqrt(np.exp(-decay*np.maximum(0,S-c)))
        if mode=="search":
            b0=combos[np.argmin((((combos@A.T-base)**2)*sw**2).sum(axis=1))][0]
        else:
            r=lsq_linear(A*sw[:,None],base*sw,bounds=(0,1))
            u=r.x
            if mode=="bls2":      # one refinement: fix the clearly decided ones, refit the rest
                fixed=(u<0.15)|(u>0.85)
                if fixed.sum()<len(u) and not fixed[0]:
                    base2=base-A[:,fixed]@np.round(u[fixed])
                    r2=lsq_linear((A[:,~fixed])*sw[:,None],base2*sw,bounds=(0,1)); u[~fixed]=r2.x
            b0=1.0 if u[0]>0.5 else 0.0
        t=lam_true(c)
        if t>0 and not SV[c]: dec[c]=t; continue
        dec[c]=math.log(c)*b0; tot+=1
        if (b0==1)!=bool(SV[c]):
            errs+=1
            if len(bad)<3: bad.append(c)
    return errs,tot,bad
for lo,hi in ((1000,1600),(5000,5600)):
    for f in (0.25,0.2,0.167,0.143):
        out=[]
        for mode,J in (("search",12),("bls",12),("bls",24),("bls",40),("bls2",24)):
            t=time.time(); r=run(lo,hi,f,J,mode); out.append(f"{mode}{J}: {'—' if r is None else r[0]}")
        print(f"{lo}-{hi} zeros to {f:.3f}πn | errors of 300 | "+"  ".join(out),flush=True)
