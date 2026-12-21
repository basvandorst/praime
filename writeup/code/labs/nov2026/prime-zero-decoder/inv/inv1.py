import numpy as np,sys,time
Z=np.fromfile('../zeros2m_rs.f64',dtype=np.float64)
import os
XMAX=int(float(os.environ.get('INVX','1e6')))
def lam_table(N):
    s=np.ones(N+1,bool);s[:2]=False
    for p in range(2,int(N**0.5)+1):
        if s[p]:s[p*p::p]=False
    ps=np.nonzero(s)[0];ns=[ps];ls=[np.log(ps)]
    q=ps[ps<=int(N**0.5)+1].astype(np.int64);k=2
    while len(q):
        pk=q**k;m=pk<=N;q=q[m];pk=pk[m]
        if len(pk)==0:break
        ns.append(pk);ls.append(np.log(q));k+=1
    n=np.concatenate(ns);l=np.concatenate(ls);o=np.argsort(n);return n[o].astype(np.float64),l[o]
NN,LL=lam_table(XMAX)
def theta(t):return t/2*np.log(t/(2*np.pi))-t/2-np.pi/8+1/(48*t)+7/(5760*t**3)
W={'sharp':lambda u:np.ones_like(u),'fade7':lambda u:np.where(u<6/7,1.0,0.5*(1+np.cos(np.pi*(u-6/7)*7))),'fejer':lambda u:1-u}
def SX(t,X,wname):
    m=NN<=X;n=NN[m];l=LL[m];ln=np.log(n);c=l*W[wname](ln/np.log(X))/(np.sqrt(n)*ln)
    out=np.zeros_like(t)
    for i in range(0,len(n),6000):
        out-=np.sin(np.outer(t,ln[i:i+6000]))@c[i:i+6000]
    return out/np.pi
def locate(T,X,wname,nz=60):
    k0=int(np.searchsorted(Z,T));g=Z[k0:k0+nz];d=2*np.pi/np.log(T/(2*np.pi))
    t=np.arange(g[0]-3*d,g[-1]+3*d,d/40);N=theta(t)/np.pi+1+SX(t,X,wname)
    lev=np.arange(k0+1,k0+nz+1)-0.5
    idx=np.searchsorted(np.maximum.accumulate(N),lev)
    ok=(idx>0)&(idx<len(t))
    est=np.full(nz,np.nan);i=idx[ok];est[ok]=t[i-1]+(lev[ok]-N[i-1])/(N[i]-N[i-1])*(t[i]-t[i-1])
    err=np.abs(est-g)/d
    return err
if __name__=='__main__':
    wname=sys.argv[2] if len(sys.argv)>2 else 'sharp'
    Ts=[100,300,1000,3000,10000,30000,100000]
    Xs=[int(float(x)) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else [10**2,10**3,10**4,10**5,10**6,10**7]
    print('weight',wname,'| fraction of 60 zeros located within 0.1 spacing (max error in spacings)')
    for X in Xs:
        t0=time.time();row=[]
        for T in Ts:
            e=locate(T,X,wname);row.append('%4.0f%% (%.2f)'%(100*np.mean(e<0.1),np.nanmax(e)))
        print('X=%-9g'%X,' '.join('T=%g: %s'%(T,r) for T,r in zip(Ts,row)),'[%.0fs]'%(time.time()-t0),flush=True)
