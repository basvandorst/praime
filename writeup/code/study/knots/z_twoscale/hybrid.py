# Cell-level test of the two-scale theorem: prime side vs hybrid dual side (Poisson e-expansion per sub-cell pair for a <= a_max,
# exact m-side for a > a_max), for class combos (1,1), (5,5), (1,5) of p, p' mod 8. Kernel units as in 9cc / z_mod8.
#   per a, sub-cells i (class c), j (class c'):  prime side  sum_{m odd} Phi(m/L) T_ij[m],  T_ij = S_i S_j - delta P_i   (ordered pairs)
#   dual side  (L/(2 sqrt(x_i x_j))) [ sum_{e>=0} s^e O_ij(2^e L) - s O_ij(L/2) ],   O_ij(L') = sum_{b odd >= 1} T_ij[b] Phihat(L' b/(x_i x_j)),  s = chi_N(2) of the combo.
import sys, math, numpy as np
from sympy import mobius
f1,f5=sys.argv[1],sys.argv[2]; lams=[float(x) for x in sys.argv[3].split(',')]; tag=sys.argv[4]
d={1:np.load(f1),5:np.load(f5)}; xc=float(d[1]['xc']); NMAX=d[1]['S'].shape[1]-1; NSUB=d[1]['S'].shape[0]
xs={c:d[c]['xs'] for c in (1,5)}; Ns={c:d[c]['Ns'] for c in (1,5)}; Ntot={c:int(d[c]['N']) for c in (1,5)}
Phi=lambda x: x**4*np.exp(-x*x/2)
def Phihat(xi):
    z=2*math.pi*np.asarray(xi,float); return math.sqrt(2*math.pi)*np.exp(-z*z/2)*(z**4-6*z*z+3)
XCUT=9.0
idx=np.arange(NMAX+1); sqf=np.ones(NMAX+1,bool); sqf[0]=False
for dd in range(2,int(math.isqrt(NMAX))+1): sqf[dd*dd::dd*dd]=False
combos=[(1,1),(5,5),(1,5)]; sgn={(1,1):1,(5,5):1,(1,5):-1}
npairs={(1,1):Ntot[1]*(Ntot[1]-1),(5,5):Ntot[5]*(Ntot[5]-1),(1,5):Ntot[1]*Ntot[5]}
def T(c,cp,i,j):
    t=d[c]['S'][i].astype(np.float64)*d[cp]['S'][j].astype(np.float64)
    if c==cp and i==j: t-=d[c]['P'][i].astype(np.float64)
    t[0]=0.0; return t
print('cell xc=%.1f N1=%d N5=%d NMAX=%d NSUB=%d'%(xc,Ntot[1],Ntot[5],NMAX,NSUB))
print('%5s %4s | %8s | %8s %8s | %8s %8s %8s | %4s'%('lam','cls','prime','hybrid','resid','C_dual','D_dual','D_prime','amax'))
rows=[]
for lam in lams:
    M=lam*xc; K=int(XCUT*M)+1; ks=idx[1:K+1][sqf[1:K+1]&(idx[1:K+1]%2==1)]; Den=Phi(ks/M).sum()
    # a_max: dual needs odd n up to XCUT*x_i x_j/(2 pi L/2) ~ 2.9 xc^2 a^2/M (largest x_i x_j ~ 1.5 xc^2 for the outer sub-cells)
    amax=1
    for a in range(1,200,2):
        if 2.9*1.5*xc*xc*a*a/M<=NMAX: amax=a
    out={}
    for cc in combos:
        c,cp=cc; s=sgn[cc]; W2=npairs[cc]/xc
        prime_tot=0.0; hyb=0.0; Cd=0.0; Dd=0.0; Dp_all=0.0
        # prime side total over odd squarefree k (all a at once)
        Tall=sum(T(c,cp,i,j) for i in range(NSUB) for j in range(NSUB))
        prime_tot=(Phi(ks/M)*Tall[ks]).sum()
        for a in range(1,int(math.sqrt(XCUT*M))+2,2):
            mu=int(mobius(a))
            if mu==0: continue
            L=M/a/a; mm=idx[1:int(XCUT*L)+2:2]
            Ha_prime=(Phi(mm/L)*Tall[mm]).sum()
            if a<=amax:
                Ca=0.0; Da=0.0
                for i in range(NSUB):
                    for j in range(NSUB):
                        Tij=T(c,cp,i,j); X=xs[c][i]*xs[cp][j]
                        def O(Lp):
                            bmax=min(NMAX,int(XCUT*X/(2*math.pi*Lp))+2); b=idx[1:bmax+1:2]
                            return (Tij[b]*Phihat(Lp*b/X)).sum()
                        pref=L/(2*math.sqrt(X))
                        ce=0.0; de=-O(L/2); e=0
                        while 2*math.pi*(2**e)*L/X<=XCUT:
                            v=O((2**e)*L)
                            if e%2==0: ce+=v
                            else: de+=v
                            e+=1
                        Ca+=pref*ce; Da+=pref*de
                hyb+=mu*(Ca+s*Da); Cd+=mu*Ca; Dd+=mu*Da
            else:
                hyb+=mu*Ha_prime
            out.setdefault(cc,{})[a]=Ha_prime
        prime_tot/=Den*W2; hyb/=Den*W2; Cd/=Den*W2; Dd/=Den*W2
        out[cc]['tot']=(prime_tot,hyb,Cd,Dd)
    # prime-side D from the three combos (all a), and the a > amax part
    Dp=sum(out[cc]['tot'][0]*(1 if cc!=(1,5) else -2) for cc in combos)/4
    for cc in combos:
        pt,hy,Cd,Dd=out[cc]['tot']
        print('%5.2f %4s | %8.3f | %8.3f %8.3f | %8.3f %8.3f %8.3f | %4d'%(lam,'%d%d'%cc,pt,hy,pt-hy,Cd,Dd,Dp,amax))
        rows.append((lam,cc[0],cc[1],pt,hy,Cd,Dd,Dp,amax))
    # D from dual for a <= amax plus prime-side D for a > amax
    # recompute properly with each combo's own normalisation
    Dtail=0.0
    for a in range(amax+2,int(math.sqrt(XCUT*M))+2,2):
        mu=int(mobius(a))
        if mu==0: continue
        vals=[out[cc][a]/(Den*npairs[cc]/xc) for cc in combos]
        Dtail+=mu*(vals[0]+vals[1]-2*vals[2])/4
    Ddual=sum(out[cc]['tot'][3]*(1 if cc!=(1,5) else 0) for cc in combos)/2   # mean of the two same-class D_dual (mixed combo's D_dual is the same functional)
    print('   lam=%.2f  D_dual(a<=amax, mean over combos)=%.3f  + D_prime(a>amax)=%.3f  => D_hybrid=%.3f   vs D_prime(all a)=%.3f'%(lam,Ddual,Dtail,Ddual+Dtail,Dp))
    rows.append((lam,0,0,Ddual,Dtail,Ddual+Dtail,Dp,0,amax))
np.save('hybrid_%s.npy'%tag,np.array(rows))
