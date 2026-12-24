# Core-1 ("dual square") part of the pair term: n = 2^e b^2 (b odd) with chi_N(n) = s^e, s = chi_N(2) = +1 (same class mod 8),
# -1 (mixed). Per pair, odd-m Poisson: (L/sqrt N)[sum_n chi(n) Phihat(Ln/N) - (s/2) sum_n chi(n) Phihat(Ln/2N)], so
# core-1 part = (L/xc) * (1/2) [ sum_{e>=0} s^e G(2^e x) - s G(x/2) ],  G(y) = sum_{b odd} Phihat(y b^2),  x = L/xc^2.
# m-side odd squares mf_a = sum_{j odd} Phi(a^2 j^2/M). Smooth parts cancel exactly (I0 = J0). Kernel units: * xc/Den.
import math, numpy as np, sys
from sympy import mobius
xc=float(sys.argv[1]); lams=[float(x) for x in sys.argv[2].split(',')]; AMAX=int(sys.argv[3])
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
def G(y):
    b=np.arange(1,int(math.sqrt(2.6/y))+3,2,dtype=float); return Phihat(y*b*b).sum()
mus={a:int(mobius(a)) for a in range(1,AMAX+1,2)}
for lam in lams:
    M=lam*xc
    K=int(8*M)+1; sq=np.ones(K+1,bool); sq[0]=False
    for d in range(2,int(math.isqrt(K))+1): sq[d*d::d*d]=False
    ks=np.nonzero(sq&(np.arange(K+1)%2==1))[0]; Den=Phi(ks/M).sum()
    out={}
    for s in (1,-1):
        tot=0.0; partial=[]
        for a in range(1,AMAX+1,2):
            mu=mus[a]
            if mu==0: continue
            L=M/a/a; x=L/xc/xc
            ser=0.0; e=0
            while 2**e*x<8: ser+=(s**e)*G(2**e*x); e+=1
            dual=(L/xc)*0.5*(ser-s*G(x/2))
            jm=np.arange(1,int(math.sqrt(10*L))+2,2,dtype=float); mf=Phi(a*a*jm*jm/M).sum()
            tot+=mu*(dual-mf)
            if a in (1,3,5,7,15,31,61,121,241,501): partial.append((a,tot*xc/Den))
        out[s]=tot*xc/Den
        print('lam=%6.2f s=%+d  K_core1 = %9.4f   partial sums (a, value):'%(lam,s,out[s]), ' '.join('%d:%.3f'%pq for pq in partial))
    print('   -> same-class %.3f  mixed %.3f  pooled(1/2 each) %.3f  D_core1=(same-mixed)/2 = %.3f'%(out[1],out[-1],(out[1]+out[-1])/2,(out[1]-out[-1])/2))
