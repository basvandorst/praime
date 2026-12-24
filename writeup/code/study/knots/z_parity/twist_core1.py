# Dual-square (core-1) part of the chi_4-TWISTED pair term, per pair N = pp' (narrow cell, N ~ xc^2), kernel units.
# Twisted sum: T(N;M) = sum_{k odd sqfree} chi_4(k) (k/N) Phi(k/M).  Mobius over odd squares a^2 (chi_4(a^2)=1):
#   T = sum_{a odd} mu(a) sum_{m>0} psi(m) Phi(m/L), L = M/a^2, psi = chi_4 (./N): odd primitive, conductor q = 4N.
# Poisson with odd f(m) = sgn(m) Phi(m/L):  sum_{m>0} psi(m) Phi(m/L) = (2L/sqrt q) sum_{n>0} psi(n) S(nL/q),
#   S(y) = int_0^inf Phi(u) sin(2 pi y u) du.   Core-1 frequencies: odd squares n = b^2 (even n killed by conductor 4N):
#   core1 dual = (2L/sqrt(4N)) sum_{b odd} S(b^2 L/(4N)) = (L/sqrt N) sum_{b odd} S(b^2 L /(4N)).
# m-side odd-square mean field mf_a = sum_{j odd} Phi(a^2 j^2/M) (same as in the even case; cancels over a to Phi(1/M)).
# Kernel units: * xc/Den, Den = sum over all odd sqfree k of Phi(k/M).
import math, numpy as np, sys
from sympy import mobius
from numpy.polynomial.hermite import hermgauss
xc=float(sys.argv[1]); lams=[float(x) for x in sys.argv[2].split(',')]; AMAX=int(sys.argv[3])
Phi=lambda x: x**4*np.exp(-x*x/2)
# S(y) = int_0^inf u^4 e^{-u^2/2} sin(2 pi y u) du : numeric on a fixed grid (Phi negligible beyond u=9)
from scipy.special import dawsn
def S(y):
    # int_0^inf u^4 e^{-u^2/2} sin(w u) du = d^4/dw^4 [sqrt2 D(w/sqrt2)] = D''''(x)/(2 sqrt2), x = w/sqrt2, w = 2 pi y
    x=2*math.pi*np.asarray(y,float)/math.sqrt(2.0)
    f0=dawsn(x); f1=1-2*x*f0; f2=-2*f0-2*x*f1; f3=-4*f1-2*x*f2; f4=-6*f2-2*x*f3
    return f4/(2*math.sqrt(2.0))
# S(y) for large y decays like 1/y^? (boundary term: Phi(0)=0 ... Phi'''(0)... ) -> oscillatory; truncate b where b^2 L/4N > 40
def Gs(y):
    bmax=int(math.sqrt(60.0/y))+3
    b=np.arange(1,bmax,2,dtype=float); return S(y*b*b).sum()
mus={a:int(mobius(a)) for a in range(1,AMAX+1,2)}
for lam in lams:
    M=lam*xc; N=xc*xc
    K=int(8*M)+1; sq=np.ones(K+1,bool); sq[0]=False
    for d in range(2,int(math.isqrt(K))+1): sq[d*d::d*d]=False
    ks=np.nonzero(sq&(np.arange(K+1)%2==1))[0]; Den=Phi(ks/M).sum()
    tot=0.0; partial=[]
    for a in range(1,AMAX+1,2):
        mu=mus[a]
        if mu==0: continue
        L=M/a/a; y=L/(4*N)
        dual=(L/math.sqrt(N))*Gs(y)
        jm=np.arange(1,int(math.sqrt(10*L))+2,2,dtype=float); mf=Phi(a*a*jm*jm/M).sum()
        tot+=mu*(dual-mf)
        if a in (1,3,5,7,15,31,61): partial.append((a,tot*xc/Den))
    print('lam=%6.2f  K_core1^twist = %9.4f   partial(a,val): %s'%(lam,tot*xc/Den,' '.join('%d:%.3f'%pq for pq in partial)),flush=True)
