# h240: corrected dual certificate (min c'z, Az<=b, z>=0  =>  opt >= -b'lambda) + a second scale.
import numpy as np, json
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack

def delta_at(b,gamma,kmax):
    out=np.full(b.shape,np.inf)
    for k in range(1,kmax+1):
        t=k*b; out=np.minimum(out,k*k*gamma+np.abs(t-np.round(t)))
    return out

def run(gamma,Rmax,M):
    K0=1.1447*gamma**(-1.0/3.0); kmax=int(3*K0)
    dmax=delta_at((np.arange(1<<16)+0.5)/(1<<17),gamma,kmax).max(); eta=dmax/K0
    F=np.fft.rfft(delta_at(np.arange(1<<20)/(1<<20),gamma,kmax))/(1<<20)
    l1full=float(2*np.abs(F[1:]).sum()+abs(F[0])); l1tr=float(2*np.abs(F[1:Rmax+1]).sum()+abs(F[0]))
    x=(np.arange(M)+0.5)/(2*M); d=delta_at(x,gamma,kmax)
    R=np.arange(Rmax+1); A=np.cos(2*np.pi*np.outer(x,R)); A[:,1:]*=2.0
    w=np.full(Rmax+1,2.0); w[0]=1.0
    Aub=vstack([csr_matrix(np.hstack([A,-A])),csr_matrix(np.hstack([-A,A]))])
    bub=np.concatenate([d+eta,-(d-eta)])
    r=linprog(np.concatenate([w,w]),A_ub=Aub,b_ub=bub,bounds=(0,None),method='highs')
    if r.status!=0: return dict(gamma=gamma,K0=K0,Rmax=Rmax,status=r.message)
    lam=-r.ineqlin.marginals; lam=np.maximum(lam,0.0)
    cert=float(-(bub@lam))                      # weak-duality lower bound, recomputed from scratch
    y=lam[:M]-lam[M:]
    dualfeas=float(np.max(np.abs(y@A)-w))       # dual feasibility: |y'A|_R <= w_R
    # independent primal check of the objective value
    c=r.x[:Rmax+1]-r.x[Rmax+1:]
    obj=float(abs(c[0])+2*np.abs(c[1:]).sum())
    xf=(np.arange(16*M)+0.5)/(32*M); df=delta_at(xf,gamma,kmax)
    G=np.cos(2*np.pi*np.outer(xf,R)); G[:,1:]*=2.0
    viol=float(np.abs(G@c-df).max())
    return dict(gamma=gamma,K0=K0,Rmax=Rmax,M=M,eta=float(eta),l1_target_full=l1full,
        l1_target_trunc=l1tr,lp_opt=float(r.fun),obj_recomputed=obj,dual_certificate=cert,
        dual_feas_viol=dualfeas,cert_matches=bool(abs(cert-r.fun)<1e-6*max(1,r.fun)),
        opt_over_full=float(r.fun)/l1full,opt_over_trunc=float(r.fun)/l1tr,
        sup_viol_on_16x_grid=viol,mass_above_Rmax=1-l1tr/l1full)

out=[run(3e-3,180,1080),run(1e-3,260,1560)]
for o in out: print(json.dumps(o,indent=1))
json.dump(out,open('lp3.json','w'),indent=1)
