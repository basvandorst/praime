import numpy as np,sys,time
from scipy.special import sici
from scipy.optimize import least_squares
from inv1 import Z,NN,LL,theta
A=6/7
xg,wg=np.polynomial.legendre.leggauss(256);v=A+(xg+1)/2*(1-A);wv=wg*(1-A)/2*0.5*(1+np.cos(np.pi*(v-A)*7))
H=0.002;SM=400.0;S=np.arange(-SM,SM+H/2,H)
def tables():
    K1=np.empty_like(S);KC=np.empty_like(S)
    for i in range(0,len(S),20000):
        s=S[i:i+20000];ss=np.where(np.abs(s)<1e-12,1e-12,s)
        K1[i:i+20000]=(np.where(np.abs(s)<1e-12,A,np.sin(A*ss)/ss)+np.cos(np.outer(s,v))@wv)/np.pi
        KC[i:i+20000]=0.5+(np.sign(s)*sici(A*np.abs(s))[0]+(np.sin(np.outer(s,v))/v)@wv)/np.pi
    return K1,KC
K1,KC=tables()
def k1(s):return np.interp(s,S,K1,left=0,right=0)
def kc(s):return np.interp(s,S,KC,left=0,right=1)
def wfun(u):return np.where(u<A,1.0,0.5*(1+np.cos(np.pi*(u-A)*7)))
def NX(t,X):
    m=NN<=X;n=NN[m];l=LL[m];ln=np.log(n);c=l*wfun(ln/np.log(X))/(np.sqrt(n)*ln)
    out=np.zeros_like(t)
    for i in range(0,len(n),4000):out-=np.sin(np.outer(t,ln[i:i+4000]))@c[i:i+4000]
    return theta(t)/np.pi+1+out/np.pi
def run(T,X,nz=60,mg=25):
    U=np.log(X);k0=int(np.searchsorted(Z,T));g=Z[k0:k0+nz];d=2*np.pi/np.log(T/(2*np.pi))
    step=min(d/10,np.pi/(4*U));t=np.arange(g[0]-(mg+6)*d,g[-1]+(mg+6)*d,step);N=NX(t,X)
    Nm=np.maximum.accumulate(N);lo=int(np.ceil(N[0]+0.5));hi=int(np.floor(Nm[-1]-0.5))
    lev=np.arange(lo,hi+1)-0.5;i=np.clip(np.searchsorted(Nm,lev),1,len(t)-1);est=t[i-1]+(lev-N[i-1])/(N[i]-N[i-1]+1e-300)*(t[i]-t[i-1])
    keep=(est>g[0]-mg*d)&(est<g[-1]+mg*d);x0=np.append(est[keep],lo-0.5+np.sum(~keep&(est<g[0])))
    sm=(t>g[0]-(mg-5)*d)&(t<g[-1]+(mg-5)*d);ts=t[sm];Ns=N[sm]
    left=np.sum(est<=g[0]-mg*d)
    def f(p):return p[-1]+np.sum(kc(U*(ts[:,None]-p[None,:-1])),axis=1)-Ns
    def J(p):return np.hstack([-U*k1(U*(ts[:,None]-p[None,:-1])),np.ones((len(ts),1))])
    x0[-1]=np.median(Ns-np.sum(kc(U*(ts[:,None]-x0[None,:-1])),axis=1))
    r=least_squares(f,x0,jac=J,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=200)
    p=np.sort(r.x[:-1]);
    e0=np.array([np.min(np.abs(est-z)) for z in g]);e1=np.array([np.min(np.abs(p-z)) for z in g])
    cnt=np.sum((p>g[0]-d/2)&(p<g[-1]+d/2))
    return e0,e1,cnt,np.sqrt(np.mean(r.fun**2))
if __name__=='__main__':
    Ts=[float(x) for x in sys.argv[1].split(',')];Xs=[float(x) for x in sys.argv[2].split(',')]
    for X in Xs:
        for T in Ts:
            t0=time.time();e0,e1,cnt,res=run(T,X)
            print('X=%-8g T=%-7g crossing: max %.1e | fit: rms %.1e max %.1e, %d zeros in window (60 true), residual %.1e [%.0fs]'%(X,T,e0.max(),np.sqrt(np.mean(e1**2)),e1.max(),cnt,res,time.time()-t0),flush=True)
