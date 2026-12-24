# Fixed-point check: prime-side pair term for window Phi_4 at scale lambda*x_c  vs  Poisson/Moebius dual side built from the
# same column sums S_n (all n). Narrow-cell approximation sqrt(pp') -> x_c, pp' -> x_c^2 (the only approximation).
import math, numpy as np, sys
d=np.load('S8.npz'); S=d['S'].astype(np.float64); P=d['P'].astype(np.float64); N=int(d['N']); xc=float(d['xc']); NMAX=len(S)-1
T=S*S-P; T[0]=0.0; n=np.arange(NMAX+1,dtype=np.float64)
sq=np.ones(NMAX+1,dtype=bool); sq[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sq[dd*dd::dd*dd]=False
osf=sq&(np.arange(NMAX+1)%2==1)                     # odd squarefree
# squares (incl. 2^e b^2): core = 1  <=> S_n == P_n (exact test)
issq=(S==P)&(np.arange(NMAX+1)>0)
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
W2=N*(N-1)/xc
from sympy import mobius
print('N=%d xc=%.1f NMAX=%d  W2=%.4f'%(N,xc,NMAX,W2))
print('%6s %10s | %10s %10s %10s %10s | %10s %8s %5s'%('lam','LHS(f)','RHS(f)','kern(sq-mf)','a=1 nonsq','a>=3 nonsq','resid','Den','amax'))
rows=[]
for lam in [0.5,0.75,1.0,1.5,2.0,3.0,4.0,6.0]:
    M=lam*xc; Den=Phi(n[osf]/M).sum(); lhs=(Phi(n[osf]/M)*T[osf]).sum()/Den/W2
    rhs=0.0; sqp=0.0; a1=0.0; arest=0.0; amax=0
    for a in range(1,61,2):
        mu=int(mobius(a))
        if mu==0: continue
        L=M/a/a; nmax=int(1.25*xc*xc/L)+1
        if nmax>NMAX: break
        amax=a
        w=Phihat(L*n[:nmax+1]/xc/xc); wo=Phihat(L*n[:nmax+1]/(2*xc*xc)); odd=(np.arange(nmax+1)%2==1)
        full=2*(L/(4*xc))*((w*T[:nmax+1]).sum()-(wo*T[:nmax+1])[odd].sum())
        sqv=2*(L/(4*xc))*((w*T[:nmax+1])[issq[:nmax+1]].sum()-(wo*T[:nmax+1])[odd&issq[:nmax+1]].sum())
        jj=np.arange(1,int(math.sqrt(8*L))+2,2,dtype=float); mfa=Phi(a*a*jj*jj/M).sum()*N*(N-1)   # m-side odd squares, (j^2/N)=1
        full-=mfa; sqv-=mfa
        rhs+=mu*full; sqp+=mu*sqv
        if a==1: a1=full-sqv
        else: arest+=mu*(full-sqv)
    rhs/=Den*W2; sqp/=Den*W2; a1/=Den*W2; arest/=Den*W2
    print('%6.2f %10.4f | %10.4f %10.4f %10.4f %10.4f | %10.4f %8.1f %5d'%(lam,lhs,rhs,sqp,a1,arest,lhs-rhs,Den,amax))
    rows.append((lam,lhs,rhs,sqp,a1,arest,amax))
np.save('fp_rows.npy',np.array(rows))
# profile V over all non-square n and over odd squarefree k, log bins
edges=np.exp(np.linspace(math.log(0.02),math.log(250),41)); r=n/xc
print('\nprofile V(r): mean (S^2-P)/P ; columns: bin, odd-sqfree k: V, count ; all non-square n: V, count')
for i in range(40):
    m1=osf&(r>=edges[i])&(r<edges[i+1])&(P>0); m2=(~issq)&(r>=edges[i])&(r<edges[i+1])&(P>0)&(np.arange(NMAX+1)>0)
    v1=(T[m1]/P[m1]); v2=(T[m2]/P[m2])
    print('[%7.3f,%7.3f) %8.4f +- %6.4f n=%7d | %8.4f +- %6.4f n=%8d'%(edges[i],edges[i+1],v1.mean(),v1.std()/math.sqrt(max(len(v1),1)),len(v1),v2.mean(),v2.std()/math.sqrt(max(len(v2),1)),len(v2)))
