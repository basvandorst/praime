import sys, math
sys.path.insert(0,'/home/bas/tien-experimenten/nacht/w4a_zerostats')
import hl
from ana import Fpair
def first_irred(D):
    for f in range((1<<D)|1,2<<D,2):
        ok=True
        for e in range(1,D//2+1):
            pass
        g=f; 
        if all(hl.pmod(f,q) for q in SMALL if 2*hl.deg(q)<=D): return f
SMALL=hl.irreducibles(12)
for D in list(range(10,17)):
    P=first_irred(D); N=D-2; mmax=2*D
    tab=hl.make(D,mmax); K=hl.K_HL(P,tab,mmax)
    kc=[min(m,N) for m in range(1,mmax+1)]
    Kd=[min(m,N+1)+2**-m for m in range(1,mmax+1)]
    f=Fpair(K,N,0.3/N); fc=Fpair(kc,N,0.3/N)
    p=(N-1)/2*Fpair(K,N,0.4/N); pc=(N-1)/2*Fpair(kc,N,0.4/N)
    print('D %d N %d F(0.3/N) HL %.5f CUE %.5f ratio %.3f | P_NN(s<0.4) HLpair %.4f CUEpair %.4f ratio %.3f | Kbump m=D-1..D+3: %s'%(D,N,f,fc,f/fc,p,pc,p/pc,' '.join('%.2f'%(K[m-1]-N) for m in range(D-1,D+4))))
