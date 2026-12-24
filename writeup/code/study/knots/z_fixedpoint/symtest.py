# Registered reciprocity test: V on PRIME moduli k = 1 mod 4, cell primes p = 1 mod 4 in [16000,32000); is V_pk(r) = V_pk(1/r)?
import math, numpy as np; from sympy import primerange
x1,x2=16000,32000; xc=math.sqrt(x1*x2)
Q=np.array([p for p in primerange(x1,x2) if p%4==1]); N=len(Q)
K=np.array([k for k in primerange(3,int(10*xc)+1) if k%4==1])
tabs={}
for p in Q:
    t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p)**2)%p]=1; tabs[int(p)]=t
X=np.empty((N,len(K)),dtype=np.int8)
for i,p in enumerate(Q): X[i]=tabs[int(p)][K%p]
nz=(X!=0).astype(np.float32); Xf=X.astype(np.float32)
S=Xf.sum(0); Pk=nz.sum(0); T=(S*S-Pk)/Pk
rng=np.random.default_rng(11); B=200; Wb=rng.multinomial(N,np.ones(N)/N,size=B).astype(np.float32)
bS=Wb@Xf; bP=(Wb**2)@nz; bT=(bS**2-bP)/bP
edges=10**np.linspace(-1,1,25); r=K/xc; ib=np.searchsorted(edges,r,side='right')-1
V=np.zeros(24); Vb=np.zeros((B,24)); cnt=np.zeros(24,int); mS=np.zeros(24)
for b in range(24):
    m=(ib==b); cnt[b]=m.sum(); V[b]=T[m].mean(); Vb[:,b]=bT[:,m].mean(1); mS[b]=S[m].mean()/math.sqrt(Pk[m].mean())
se=Vb.std(0)
print('cell N=%d primes=1mod4, prime moduli k=1mod4: %d; 24 log bins 0.1..10'%(N,len(K)))
print('%5s %18s %8s %8s %6s %8s | %18s %8s %8s %6s | %7s'%('pair','bin r>1','V','se','cnt','<S>/rtP','mirror bin','V','se','cnt','pull'))
fails2=0; fail4=False
for j in range(12):
    hi=23-j; lo=j   # bin lo is the mirror of bin hi
    pull=(V[hi]-V[lo])/math.sqrt(se[hi]**2+se[lo]**2)
    fails2+=abs(pull)>2; fail4|=abs(pull)>4
    print('%5d [%7.3f,%7.3f) %8.4f %8.4f %6d %8.3f | [%7.3f,%7.3f) %8.4f %8.4f %6d | %7.2f'%(j,edges[hi],edges[hi+1],V[hi],se[hi],cnt[hi],mS[hi],edges[lo],edges[lo+1],V[lo],se[lo],cnt[lo],pull))
print('pairs with |pull|>2: %d of 12; any |pull|>4: %s'%(fails2,fail4))
np.savez('symtest.npz',edges=edges,V=V,se=se,cnt=cnt,mS=mS)
