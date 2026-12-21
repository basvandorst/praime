import numpy as np,sys
from scipy.special import sici
from scipy.optimize import least_squares
import inv3
from inv3 import NN,LL,theta,Z,S
def setw(mode):
    if mode=='fejer':
        ss=np.where(np.abs(S)<1e-9,1e-9,S);inv3.K1[:]=(1-np.cos(ss))/(np.pi*ss*ss);inv3.KC[:]=0.5+(np.sign(S)*sici(np.abs(ss))[0]-(1-np.cos(ss))/ss)/np.pi
        inv3.wfun=lambda u:1-u
def run(T,X,nz=60,mg=25,ext=60):
    U=np.log(X);k0=int(np.searchsorted(Z,T));g=Z[k0:k0+nz];d=2*np.pi/np.log(T/(2*np.pi))
    step=min(d/10,np.pi/(4*U));t=np.arange(g[0]-(mg+ext)*d,g[-1]+(mg+ext)*d,step);N=inv3.NX(t,X)
    Nm=np.maximum.accumulate(N);lo=int(np.ceil(N[0]+0.5));hi=int(np.floor(Nm[-1]-0.5))
    lev=np.arange(lo,hi+1)-0.5;i=np.clip(np.searchsorted(Nm,lev),1,len(t)-1);est=t[i-1]+(lev-N[i-1])/(N[i]-N[i-1]+1e-300)*(t[i]-t[i-1])
    keep=(est>g[0]-mg*d)&(est<g[-1]+mg*d);fixed=est[~keep]
    sm=(t>g[0]-(mg-5)*d)&(t<g[-1]+(mg-5)*d);ts=t[sm];tm=ts.mean()
    off=np.sum(inv3.kc(U*(ts[:,None]-fixed[None,:])),axis=1);Ns=N[sm]-off
    p0=est[keep];x0=np.concatenate([p0,[np.median(Ns-np.sum(inv3.kc(U*(ts[:,None]-p0[None,:])),axis=1)),0.0]])
    f=lambda p:p[-2]+p[-1]*(ts-tm)+np.sum(inv3.kc(U*(ts[:,None]-p[None,:-2])),axis=1)-Ns
    J=lambda p:np.hstack([-U*inv3.k1(U*(ts[:,None]-p[None,:-2])),np.ones((len(ts),1)),(ts-tm)[:,None]])
    r=least_squares(f,x0,jac=J,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=300)
    p=np.sort(r.x[:-2]);return np.array([np.min(np.abs(p-z)) for z in g])
mode=sys.argv[1];setw(mode)
for X in [30,100,300]:
    out='%-6s X=%-4d'%(mode,X)
    for r in [2.5,2.0,1.6,1.3]:
        T=2*np.pi*(X/r)**2;e=run(T,X);out+='  ratio %.1f: max %.1e'%(r,e.max())
    print(out,flush=True)
