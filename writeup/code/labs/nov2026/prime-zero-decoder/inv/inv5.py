import numpy as np,sys,time
from scipy.optimize import least_squares
from inv3 import k1,kc,wfun,A,NN,LL,theta
X=float(sys.argv[1]);TMAX=float(sys.argv[2]);U=np.log(X)
m=NN<=X;n=NN[m];ln=np.log(n);coef=LL[m]*wfun(ln/U)/(np.sqrt(n)*ln)
print('prime powers used:',len(n),'primes:',int(np.sum(np.abs(LL[m]-ln)<1e-12)),flush=True)
def pole(t):
    out=np.ones_like(t);sel=t<600
    if sel.any():
        nu=200000;u=(np.arange(nu)+0.5)*U/nu;f=wfun(u/U)*np.cosh(u/2)/u*U/nu
        for i in np.nonzero(sel)[0]:out[i]=2/np.pi*np.sum(f*np.sin(t[i]*u))
    return out
def NX(t):
    s=np.zeros_like(t)
    for i in range(0,len(t),20000):s[i:i+20000]=-np.sin(np.outer(t[i:i+20000],ln))@coef
    return theta(t)/np.pi+1+s/np.pi+pole(t)-1
t0=time.time()
dmin=2*np.pi/np.log(TMAX/(2*np.pi));step=min(dmin/10,np.pi/(4*U))
t=np.arange(10.0,TMAX+60,step);N=NX(t);Nm=np.maximum.accumulate(N)
lev=np.arange(1,int(np.floor(Nm[-1]-0.5))+1)-0.5;i=np.clip(np.searchsorted(Nm,lev),1,len(t)-1)
est=t[i-1]+(lev-N[i-1])/(N[i]-N[i-1]+1e-300)*(t[i]-t[i-1])
print('crossing estimates:',len(est),'[%.0fs]'%(time.time()-t0),flush=True)
B=60;MG=25;out=np.full(len(est),np.nan)
for b0 in range(0,len(est),B):
    a=max(0,b0-MG);b=min(len(est),b0+B+MG);p0=est[a:b]
    d=2*np.pi/np.log(max(p0.mean(),20)/(2*np.pi))
    lo=10.0 if a==0 else p0[0]+5*d;hi=p0[-1]+3*d if b==len(est) else p0[-1]-5*d
    sm=(t>lo)&(t<hi);ts=t[sm];Ns=N[sm]
    x0=np.append(p0,np.median(Ns-np.sum(kc(U*(ts[:,None]-p0[None,:])),axis=1)))
    f=lambda p:p[-1]+np.sum(kc(U*(ts[:,None]-p[None,:-1])),axis=1)-Ns
    J=lambda p:np.hstack([-U*k1(U*(ts[:,None]-p[None,:-1])),np.ones((len(ts),1))])
    r=least_squares(f,x0,jac=J,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=300)
    p=np.sort(r.x[:-1]);out[b0:min(b0+B,len(est))]=p[b0-a:b0-a+min(B,len(est)-b0)]
print('fitted all windows [%.0fs]'%(time.time()-t0),flush=True)
Z=np.fromfile('../zeros2m_rs.f64',dtype=np.float64);ztrue=Z[Z<=out[-1]+0.5]
KEEP=float(sys.argv[4]) if len(sys.argv)>4 else TMAX
keep=out[out<=KEEP];zt=Z[Z<=KEEP]
print('recovered zeros up to %g: %d, true count %d'%(KEEP,len(keep),len(zt)))
if len(keep)==len(zt):
    e=np.abs(keep-zt);print('max error %.2e, rms %.2e, worst at zero #%d (t=%.3f); errors above 1e-3: %d'%(e.max(),np.sqrt(np.mean(e**2)),e.argmax()+1,zt[e.argmax()],np.sum(e>1e-3)));print('indices above 1e-3:',list(np.nonzero(e>1e-3)[0]+1))
keep.astype(np.float64).tofile(sys.argv[3])
