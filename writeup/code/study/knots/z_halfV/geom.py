# Derived kernel part K_0(lambda) for the fresh cell: Poisson dual core-1 frequencies n = 2^e m^2 (T = N(N-1); class 1 mod 8) minus the m-side odd-square
# mean field, Moebius over odd squarefree a; depends only on N, x_c. Kernel units A/(Den W^2), Den analytic (odd squarefree density 4/pi^2).
import math, numpy as np
from sympy import primerange, mobius
x1,x2=200000,280000
Q=np.array([p for p in primerange(x1,x2) if p%8==1]); N=len(Q); xc=math.sqrt(x1*x2)
print('cell [%d,%d) p=1 mod 8: N=%d xc=%.1f (N-1)/xc=%.5f'%(x1,x2,N,xc,(N-1)/xc))
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
W2=N*(N-1)/xc; cPhi=3*math.sqrt(math.pi/2)
import sys
AMAX=int(sys.argv[1]) if len(sys.argv)>1 else 199
print('AMAX',AMAX)
rows=[]
for lam in [0.5,0.75,1.0,1.5,2.0,3.0,4.0,6.0,10.0,20.0,50.0,100.0]:
    M=lam*xc; Den=(4/math.pi**2)*M*cPhi; K=0.0
    for a in range(1,AMAX+1,2):
        mu=int(mobius(a))
        if mu==0: continue
        L=M/a/a
        # core-1 integers n = 2^e m^2 (class 1 mod 8: (2/p) = 1, so S_n = P_n for all of them); odd n only for e = 0, m odd
        sqv=0.0
        for e in range(0,40):
            top=1.5*xc*xc/L/2**e
            if top<1: break
            mm=np.arange(1,int(math.sqrt(top))+2,2,dtype=float); nn=(2.0**e)*mm*mm   # odd m: core-1 n = 2^e m^2 uniquely
            w=Phihat(L*nn/xc/xc); sqv+=w.sum()
            if e==0:
                wo=Phihat(L*nn/(2*xc*xc)); sqv-=wo.sum()
        sqv*=2*(L/(4*xc))*N*(N-1)
        jj=np.arange(1,int(math.sqrt(8*L))+2,2,dtype=float); mfa=Phi(a*a*jj*jj/M).sum()*N*(N-1)
        K+=mu*(sqv-mfa)
    K/=Den*W2
    print('lam %7.2f  K0 = %8.4f ku  -> V-equivalent K0*(N-1)/xc = %.5f'%(lam,K,K*(N-1)/xc))
    rows.append((lam,K))
np.save('K0_rows.npy',np.array(rows))
