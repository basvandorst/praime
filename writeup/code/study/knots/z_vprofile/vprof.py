# Column sums for a cell [x1,x2) of primes p = c mod 4, odd squarefree k <= 9*x_c; V(r) profile with prime bootstrap; k/M control profile.
import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); cls=int(sys.argv[3]); out=sys.argv[4]
rng=np.random.default_rng(1)
Q=np.array([p for p in primerange(x1,x2) if p%4==cls]); N=len(Q); xc=math.sqrt(x1*x2)
tabs={}
for p in Q:
    t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p)**2)%p]=1; tabs[int(p)]=t
KMAX=int(9*xc)+1; SEG=200_000
rb=np.exp(np.linspace(math.log(0.02),math.log(9),25))  # 24 bins as in pooled_profile.log
kb=np.array([0,.1,.2,.3,.4,.5,.6,.7,.8,1.0,1.2,1.5,2,2.5,3,4,5,7.5])*21161.0
B=200; Wb=rng.multinomial(N,np.ones(N)/N,size=B).astype(np.float64)  # bootstrap weights
nb=len(rb)-1; nk=len(kb)-1
T=np.zeros(nb); Pm=np.zeros(nb); cnt=np.zeros(nb); T2=np.zeros(nb); Tb=np.zeros((B,nb)); Pb=np.zeros((B,nb))
Tk=np.zeros(nk); Pk=np.zeros(nk); cntk=np.zeros(nk); Tkb=np.zeros((B,nk)); Pkb=np.zeros((B,nk))
# split by k mod 4
T4=np.zeros((2,nb)); P4=np.zeros((2,nb))
for lo in range(1,KMAX+1,SEG):
    hi=min(lo+SEG,KMAX+1); k=np.arange(lo,hi); sq=np.ones(hi-lo,dtype=bool)
    for d in range(2,int(math.isqrt(hi))+1): sq[(-lo)%(d*d)::d*d]=False
    k=k[sq&(k%2==1)]
    X=np.empty((N,len(k)),dtype=np.int8)
    for i,p in enumerate(Q): X[i]=tabs[int(p)][k%p]
    S=X.sum(0,dtype=np.int64); P=(X!=0).sum(0,dtype=np.int64); Tt=(S*S-P).astype(np.float64)
    Sb=Wb@X.astype(np.float32); Pbk=Wb@(X!=0).astype(np.float32); Tbk=Sb*Sb-Pbk  # bootstrap: sum_p w_p chi; diag w_p^2 approx -> use Sb^2 - sum w^2 [chi!=0]
    W2=(Wb**2)@(X!=0).astype(np.float32); Tbk=Sb*Sb-W2
    r=k/xc; ib=np.searchsorted(rb,r,side='right')-1
    ok=(ib>=0)&(ib<nb)
    np.add.at(T,ib[ok],Tt[ok]); np.add.at(Pm,ib[ok],P[ok]); np.add.at(cnt,ib[ok],1); np.add.at(T2,ib[ok],Tt[ok]**2)
    for b in range(nb):
        m=ok&(ib==b)
        if m.any():
            Tb[:,b]+=Tbk[:,m].sum(1); Pb[:,b]+=Pbk[:,m].sum(1)
            for c in (0,1):
                mm=m&((k%4)==(1 if c==0 else 3)); T4[c,b]+=Tt[mm].sum(); P4[c,b]+=P[mm].sum()
    ik=np.searchsorted(kb,k,side='right')-1; okk=(ik>=0)&(ik<nk)
    np.add.at(Tk,ik[okk],Tt[okk]); np.add.at(Pk,ik[okk],P[okk]); np.add.at(cntk,ik[okk],1)
    for b in range(nk):
        m=okk&(ik==b)
        if m.any(): Tkb[:,b]+=Tbk[:,m].sum(1); Pkb[:,b]+=Pbk[:,m].sum(1)
V=T/np.maximum(Pm,1); Vb=Tb/np.maximum(Pb,1); se=Vb.std(0); sek_spread=np.sqrt(np.maximum(T2/np.maximum(cnt,1)-(T/np.maximum(cnt,1))**2,0))/np.sqrt(np.maximum(cnt,1))/np.maximum(Pm/np.maximum(cnt,1),1)
Vk=Tk/np.maximum(Pk,1); Vkb=Tkb/np.maximum(Pkb,1); sek=Vkb.std(0)
V4=T4/np.maximum(P4,1)
np.savez(out,rb=rb,V=V,se=se,sespread=sek_spread,cnt=cnt,Vb=Vb,kb=kb,Vk=Vk,sek=sek,cntk=cntk,V4=V4,N=N,xc=xc)
print('cell [%d,%d) class %d: N=%d xc=%.1f'%(x1,x2,cls,N,xc))
for b in range(nb): print('r [%6.3f,%6.3f) n=%6d V=%+.4f +- %.4f (boot) +- %.4f (spread) k=1mod4 %+.4f  k=3mod4 %+.4f'%(rb[b],rb[b+1],cnt[b],V[b],se[b],sek_spread[b],V4[0,b],V4[1,b]))
print('k/M (M=21161) bins:')
for b in range(nk): print('kM [%5.2f,%5.2f) n=%6d V=%+.4f +- %.4f'%(kb[b]/21161,kb[b+1]/21161,cntk[b],Vk[b],sek[b]))
