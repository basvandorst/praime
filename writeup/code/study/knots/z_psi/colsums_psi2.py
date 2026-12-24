# Column sums S_n = sum_{p in cell} (n/p) for n <= NMAX, cell = primes p = c (mod 8) in [x1,x2), plus 16 prime-group sums on odd n.
import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); c=int(sys.argv[3]); NMAX=int(float(sys.argv[4])); out=sys.argv[5]
Q=np.array([p for p in primerange(x1,x2) if p%8==c]); N=len(Q); xc=math.sqrt(x1*x2); NG=16
S=np.zeros(NMAX+1,dtype=np.int32); nodd=(NMAX+1)//2   # odd n = 2i+1, i < nodd
SG=np.zeros((NG,nodd),dtype=np.int16); Ng=np.zeros(NG,dtype=np.int64)
for i,p in enumerate(Q):
    p=int(p); g=i%NG; Ng[g]+=1
    t=-np.ones(p,dtype=np.int8); t[0]=0; t[(np.arange(1,p,dtype=np.int64)**2)%p]=1
    reps=NMAX//p+1; full=np.tile(t,reps)[:NMAX+1]
    S+=full; SG[g]+=full[1::2]
# P_n = number of cell primes not dividing n
P=np.full(NMAX+1,N,dtype=np.int16)
for p in Q:
    P[int(p)::int(p)]-=1
np.savez(out,S=S[1::2],P=P[1::2],SG=SG,Ng=Ng,Q=Q,xc=xc,N=N,odd=1,NMAX=NMAX)
print('cell [%d,%d) class %d: N=%d xc=%.1f NMAX=%d'%(x1,x2,c,N,xc,NMAX))
