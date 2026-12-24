import math, numpy as np
from sympy import mobius
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
def K0(N,xc,lam,verbose=False):
    M=lam*xc; Den=(4/math.pi**2)*M*3*math.sqrt(math.pi/2); W2=N*(N-1)/xc; K=0.0
    for a in range(1,201,2):
        mu=int(mobius(a))
        if mu==0: continue
        L=M/a/a; sqv=0.0
        for e in range(0,40):
            top=1.5*xc*xc/L/2**e
            if top<1: break
            mm=np.arange(1,int(math.sqrt(top))+2,dtype=float); nn=(2.0**e)*mm*mm
            sqv+=Phihat(L*nn/xc/xc).sum()
            if e==0: sqv-=Phihat(L*nn/(2*xc*xc))[mm%2==1].sum()
        sqv*=2*(L/(4*xc))*N*(N-1)
        jj=np.arange(1,int(math.sqrt(8*L))+2,2,dtype=float); mfa=Phi(a*a*jj*jj/M).sum()*N*(N-1)
        if verbose and a<=9: print('  a=%d mu=%d sqv=%.1f mfa=%.1f diff/(DenW2)=%.4f'%(a,mu,sqv,mfa,mu*(sqv-mfa)/Den/W2))
        K+=mu*(sqv-mfa)
    return K/Den/W2
print('S8 geometry N=390 xc=22627.4: lam=1 ->',K0(390,22627.4,1.0,True),' lam=4 ->',K0(390,22627.4,4.0))
print('new geometry N=1597 xc=236643: lam=1 ->',K0(1597,236643.2,1.0,True))
