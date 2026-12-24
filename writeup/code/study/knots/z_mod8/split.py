# Mod-8 class split of the self-dual pair term: prime side for (1,1),(5,5),(1,5) and the Poisson dual side split into
# C (even dual frequencies, class-blind) + chi_N(2) * D (odd dual frequencies), from the same column sums.
import math, sys, numpy as np
from sympy import mobius
f1,f5=sys.argv[1],sys.argv[2]; lams=[float(x) for x in sys.argv[3].split(',')]
d1=np.load(f1); d5=np.load(f5); xc=float(d1['xc']); NMAX=len(d1['S'])-1
S={1:d1['S'].astype(np.float64),5:d5['S'].astype(np.float64)}; P={1:d1['P'].astype(np.float64),5:d5['P'].astype(np.float64)}
N={1:int(d1['N']),5:int(d5['N'])}
n=np.arange(NMAX+1,dtype=np.float64); idx=np.arange(NMAX+1)
sq=np.ones(NMAX+1,dtype=bool); sq[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sq[dd*dd::dd*dd]=False
osf=sq&(idx%2==1); odd=(idx%2==1)
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
def Tdir(c,cp):
    if c==cp: T=S[c]*S[c]-P[c]
    else: T=S[c]*S[cp]
    T[0]=0.0; return T
combos=[(1,1),(5,5),(1,5)]
W2={(1,1):N[1]*(N[1]-1)/xc,(5,5):N[5]*(N[5]-1)/xc,(1,5):N[1]*N[5]/xc}
npairs={(1,1):N[1]*(N[1]-1),(5,5):N[5]*(N[5]-1),(1,5):N[1]*N[5]}
sgn={(1,1):1,(5,5):1,(1,5):-1}
T={cc:Tdir(*cc) for cc in combos}
print('xc=%.1f N1=%d N5=%d NMAX=%d'%(xc,N[1],N[5],NMAX))
print('%5s %5s | %8s | %8s %8s %8s %8s | %8s %4s'%('lam','cls','prime','dual','C','D','resid','Dsq','amax'))
res={}
for lam in lams:
    M=lam*xc; Den=Phi(n[osf]/M).sum()
    for cc in combos:
        s=sgn[cc]; Tc=T[cc]; lhs=(Phi(n[osf]/M)*Tc[osf]).sum()/Den/W2[cc]
        Ctot=0.0; Dtot=0.0; Dsq=0.0; amax=0
        for a in range(1,101,2):
            mu=int(mobius(a))
            if mu==0: continue
            L=M/a/a; nmax=int(2.6*xc*xc/L)+1     # need odd n up to 1.25*xc^2/(L/2)
            if nmax>NMAX: break
            amax=a
            no=idx[1:nmax+1:2].astype(np.float64); To=Tc[1:nmax+1:2]
            # C_a: even powers of 2 on odd cores
            Ca=0.0; e=0
            while True:
                w=Phihat((2**e)*L*no/xc/xc); v=(w*To).sum()
                Ca+=v
                if 2**e*L/xc/xc*1.0>6: break
                e+=2
            # D_a: odd powers minus the half scale
            Da=0.0; e=1
            while True:
                w=Phihat((2**e)*L*no/xc/xc); Da+=(w*To).sum()
                if 2**e*L/xc/xc*1.0>6: break
                e+=2
            wo=Phihat(L*no/(2*xc*xc)); Da-=(wo*To).sum()
            # squares part of D_a (odd squares at scale L/2) for reference
            jj=np.arange(1,int(math.sqrt(2.6*xc*xc/L))+2,2,dtype=float)
            Dsqa=-(Phihat(L*jj*jj/(2*xc*xc))*(npairs[cc]*np.ones_like(jj))).sum()
            jm=np.arange(1,int(math.sqrt(8*L))+2,2,dtype=float); mfa=Phi(a*a*jm*jm/M).sum()*npairs[cc]
            Ca=(L/(2*xc))*Ca-mfa; Da=(L/(2*xc))*Da; Dsqa=(L/(2*xc))*Dsqa
            Ctot+=mu*Ca; Dtot+=mu*Da; Dsq+=mu*Dsqa
        Ctot/=Den*W2[cc]; Dtot/=Den*W2[cc]; Dsq/=Den*W2[cc]
        dual=Ctot+s*Dtot
        res[(lam,cc)]=(lhs,dual,Ctot,Dtot,Dsq)
        print('%5.2f %5s | %8.3f | %8.3f %8.3f %8.3f %8.3f | %8.3f %4d'%(lam,'%d%d'%cc,lhs,dual,Ctot,Dtot,lhs-dual,Dsq,amax))
    p11,p55,p15=[res[(lam,cc)][0] for cc in combos]
    print('   lam=%.2f prime side: pair11-pair55=%.3f  Dprime=(p11+p55-2p15)/4=%.3f   Cprime=(p11+p55+2p15)/4=%.3f'%(lam,p11-p55,(p11+p55-2*p15)/4,(p11+p55+2*p15)/4))
np.save('split_res.npy',np.array([(lam,cc[0],cc[1])+res[(lam,cc)] for lam in lams for cc in combos]))
