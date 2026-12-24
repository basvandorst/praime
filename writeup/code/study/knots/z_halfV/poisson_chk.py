# Check the Poisson identity for one pair N = p p' (p, p' = 1 mod 8), odd m, window Phi(m/L):
#   sum_{m odd} Phi(m/L) (m/N)  ?=  (L/(2 sqrt N)) [ sum_n Phihat(L n / N) (n/N) - sum_{n odd} Phihat(L n/(2N)) (n/N) ]
import math, numpy as np
from sympy import jacobi_symbol
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
p,q=22441,22697   # both 1 mod 8
assert p%8==1 and q%8==1
N=p*q; sN=math.sqrt(N)
def chi(n): return jacobi_symbol(int(n),N)
for L in [sN*0.5, sN, 2*sN]:
    m=np.arange(1,int(8*L)+1,2); lhs=sum(Phi(mm/L)*chi(mm) for mm in m)
    nmax=int(1.5*N/L)+1
    n=np.arange(1,nmax+1); c=np.array([chi(x) for x in n],float)
    rhs=(L/(2*sN))*((Phihat(L*n/N)*c).sum()-(Phihat(L*n/(2*N))*c)[n%2==1].sum())
    # pieces: core-1 part of the dual (n with chi = 1 and n = 2^e m^2)
    import sympy
    core1=np.array([sympy.factorint(int(x)).keys()<= {2} or all(e%2==0 for pp,e in sympy.factorint(int(x)).items() if pp!=2) for x in n])
    dual_sq=(L/(2*sN))*((Phihat(L*n/N)*c)[core1].sum()-(Phihat(L*n/(2*N))*c)[core1&(n%2==1)].sum())
    j=np.arange(1,int(math.sqrt(8*L))+2,2); mf=Phi(j*j/L).sum()
    print('L/sqrtN=%.2f  LHS=%.4f  RHS=%.4f  (dual core1 part %.4f, m-side odd squares mf %.4f, ratio %.3f)'%(L/sN,lhs,rhs,dual_sq,mf,dual_sq/mf))
