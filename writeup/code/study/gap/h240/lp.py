# h240: is the Wiener norm 0.3 forced, or an artefact of the particular weight?
# minimise ||hat G||_1 over even G with ||G - delta||_inf <= eta.
import numpy as np, json
from scipy.optimize import linprog
from scipy.sparse import csr_matrix, vstack

def delta_at(b, gamma, kmax):
    out=np.full(b.shape, np.inf)
    for k in range(1,kmax+1):
        t=k*b; out=np.minimum(out, k*k*gamma+np.abs(t-np.round(t)))
    return out

def solve(gamma, Rmax, mult, etafac, tag):
    K0=1.1447*gamma**(-1.0/3.0); kmax=int(3*K0)
    M=mult*Rmax
    x=(np.arange(M)+0.5)/(2*M)          # even function: half period suffices
    d=delta_at(x,gamma,kmax)
    dmax=d.max()
    eta=etafac*dmax
    # design matrix: G(x) = c0 + 2 sum_{R>=1} cR cos(2 pi R x)
    R=np.arange(Rmax+1)
    A=np.cos(2*np.pi*np.outer(x,R)); A[:,1:]*=2.0
    # variables [p (Rmax+1), m (Rmax+1)], c = p - m, p,m >= 0
    w=np.full(Rmax+1,2.0); w[0]=1.0
    cobj=np.concatenate([w,w])
    Aub=vstack([csr_matrix(np.hstack([A,-A])), csr_matrix(np.hstack([-A,A]))])
    bub=np.concatenate([d+eta, -(d-eta)])
    r=linprog(cobj, A_ub=Aub, b_ub=bub, bounds=(0,None), method='highs')
    assert r.status==0, r.message
    c=r.x[:Rmax+1]-r.x[Rmax+1:]
    # true l1 of the target restricted to |R|<=Rmax, same convention
    FFT=np.fft.rfft(delta_at(np.arange(4*M)/(4*M),gamma,kmax))/(4*M)
    l1_full=2*np.abs(FFT[1:]).sum()+abs(FFT[0])
    l1_trunc=2*np.abs(FFT[1:Rmax+1]).sum()+abs(FFT[0])
    # verification on a 16x finer grid: true sup violation of the LP solution
    xf=(np.arange(16*M)+0.5)/(32*M); df=delta_at(xf,gamma,kmax)
    Gf=np.cos(2*np.pi*np.outer(xf,R)); Gf[:,1:]*=2.0; Gf=Gf@c
    viol=float(np.abs(Gf-df).max())
    return dict(tag=tag, gamma=gamma, K0=K0, Rmax=Rmax, Mgrid=M, dmax=dmax, eta=eta,
        eta_over_dmax=etafac, lp_opt=float(r.fun), l1_target_full=float(l1_full),
        l1_target_trunc=float(l1_trunc), ratio_to_full=float(r.fun/l1_full),
        ratio_to_trunc=float(r.fun/l1_trunc), sup_viol_fine=viol, feasible_fine=bool(viol<=eta*1.0000001))

out=[]
for gamma,Rmax,mult in ((1e-3,260,6),(1e-4,460,5)):
    K0=1.1447*gamma**(-1.0/3.0)
    out.append(solve(gamma,Rmax,mult,1.0/K0,'P4 eta=dmax/K0'))   # the budget-forced precision
    out.append(solve(gamma,Rmax,mult,1.0,'P5 control eta=dmax'))
    print(json.dumps(out[-2],indent=1)); print(json.dumps(out[-1],indent=1))
json.dump(out,open('lp.json','w'),indent=1)
