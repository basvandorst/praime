# h240: sandwich the continuum optimum, with a dual certificate for the lower bound.
import numpy as np, json
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, hstack as shstack, vstack

def delta_at(b,gamma,kmax):
    out=np.full(b.shape,np.inf)
    for k in range(1,kmax+1):
        t=k*b; out=np.minimum(out,k*k*gamma+np.abs(t-np.round(t)))
    return out

def lp(gamma,Rmax,M,eta,kmax):
    x=(np.arange(M)+0.5)/(2*M); d=delta_at(x,gamma,kmax)
    R=np.arange(Rmax+1); A=np.cos(2*np.pi*np.outer(x,R)); A[:,1:]*=2.0
    w=np.full(Rmax+1,2.0); w[0]=1.0
    Aub=vstack([csr_matrix(np.hstack([A,-A])),csr_matrix(np.hstack([-A,A]))])
    bub=np.concatenate([d+eta,-(d-eta)])
    r=linprog(np.concatenate([w,w]),A_ub=Aub,b_ub=bub,bounds=(0,None),method='highs')
    if r.status!=0: return None
    c=r.x[:Rmax+1]-r.x[Rmax+1:]
    # dual certificate: y = yplus - yminus from the two constraint blocks
    lam=-r.ineqlin.marginals            # >= 0
    y=lam[:M]-lam[M:]
    lower=float(y@d-eta*np.abs(y).sum())
    dualfeas=float(np.max(np.abs(y@A)-w))   # must be <= 0
    return dict(opt=float(r.fun),c=c,A=A,d=d,R=R,w=w,dual_lower=lower,dual_viol=dualfeas)

def verify(c,R,gamma,kmax,M):
    xf=(np.arange(16*M)+0.5)/(32*M); df=delta_at(xf,gamma,kmax)
    G=np.cos(2*np.pi*np.outer(xf,R)); G[:,1:]*=2.0
    return float(np.abs(G@c-df).max())

out=[]
for gamma,Rmax,M in ((1e-3,260,1560),(1e-4,300,1500)):
    K0=1.1447*gamma**(-1.0/3.0); kmax=int(3*K0)
    dmax=delta_at((np.arange(1<<16)+0.5)/(1<<17),gamma,kmax).max()
    eta=dmax/K0
    F=np.fft.rfft(delta_at(np.arange(1<<20)/(1<<20),gamma,kmax))/(1<<20)
    l1full=2*np.abs(F[1:]).sum()+abs(F[0]); l1tr=2*np.abs(F[1:Rmax+1]).sum()+abs(F[0])
    lo=lp(gamma,Rmax,M,eta,kmax)
    rec=dict(gamma=gamma,K0=K0,Rmax=Rmax,M=M,dmax=float(dmax),eta=float(eta),
             l1_target_full=float(l1full),l1_target_trunc=float(l1tr))
    if lo:
        rec.update(lower_grid_LP=lo['opt'],dual_lower=lo['dual_lower'],dual_viol=lo['dual_viol'],
                   lower_over_full=lo['opt']/float(l1full),lower_over_trunc=lo['opt']/float(l1tr))
        hi=lp(gamma,Rmax,M,0.85*eta,kmax)
        if hi:
            v=verify(hi['c'],hi['R'],gamma,kmax,M)
            rec.update(upper_LP=hi['opt'],upper_sup_viol=v,upper_is_feasible=bool(v<=eta),
                       upper_over_full=hi['opt']/float(l1full))
    out.append(rec); print(json.dumps(rec,indent=1))
json.dump(out,open('lp2.json','w'),indent=1)
