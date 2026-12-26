import numpy as np, json, math
Y=10**12; X=700000
def psi(u): return u-np.floor(u)-0.5
xs=np.arange(X+1,2*X+1,dtype=np.int64); xf=xs.astype(np.float64)
gam=Y/xf**3; beta=((Y%(xs*xs))/(xs*xs)).astype(np.float64)
Kmax=int(1.145*gam.max()**(-1/3))+3; best=np.full(len(xs),np.inf); bk=np.zeros(len(xs),dtype=np.int64)
for k in range(1,Kmax+1):
    v=k*k*gam+np.abs(k*beta-np.round(k*beta)); ok=(v<best)&(k<=1.145*gam**(-1/3)+2); best[ok]=v[ok]; bk[ok]=k
a=1-best; tl=psi(Y/xf-a)
for lev in [n for n in range(0,5) if X<math.sqrt(Y/max(n,1e-9))<=2*X]:
    xstar=math.sqrt(Y/lev); gs=Y/xstar**3; cstar=(Y/xstar)%1
    print('lev',lev,'xstar',xstar,'gamma',gs,'g^-1/2',gs**-0.5,'cstar',cstar)
    for dt in [-2000,-1000,-500,-200,-100,-50,-10,-3,-1,0,1,3,10,50,100,200,500,1000,2000]:
        i=int(round(xstar))+dt-(X+1); t=xf[i]-xstar
        model=psi(cstar+gs*t*t+gs+2*gs*abs(t))
        print(f"{dt:6d} k={bk[i]} beta'={beta[i]:.5f} ||b||={abs(beta[i]-round(beta[i])):.5f} 2g|t|={2*gs*abs(t):.5f} a={a[i]:.5f} tilted={tl[i]:+.4f} model={float(model):+.4f}  Y/x mod1={(Y/xf[i])%1:.4f} c*+g t^2={(cstar+gs*t*t)%1:.4f}")
