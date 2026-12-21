import numpy as np,sys,time
from inv1 import *
Ts=[100,1000,10000,100000]
for wname in sys.argv[2].split(','):
    print('weight',wname,'| absolute error of the located zeros: rms / max (60 zeros per height)')
    for X in [int(float(x)) for x in sys.argv[3].split(',')]:
        t0=time.time();row=[]
        for T in Ts:
            k0=int(np.searchsorted(Z,T));d=2*np.pi/np.log(T/(2*np.pi))
            e=locate(T,max(X,2),wname)*d if X>1 else None
            if X<=1:
                g=Z[k0:k0+60];t=np.arange(g[0]-3*d,g[-1]+3*d,d/400);N=theta(t)/np.pi+1;lev=np.arange(k0+1,k0+61)-0.5;i=np.searchsorted(N,lev);est=t[i-1]+(lev-N[i-1])/(N[i]-N[i-1])*(t[i]-t[i-1]);e=np.abs(est-g)
            row.append('%.1e / %.1e'%(np.sqrt(np.nanmean(e**2)),np.nanmax(e)))
        print('X=%-9g'%X,' '.join('T=%g: %s'%(T,r) for T,r in zip(Ts,row)),'[%.0fs]'%(time.time()-t0),flush=True)
