# Column sums S_n = sum_{p in cell} (n/p) for ALL n = 1..NMAX (Legendre tables), cell = primes p = c mod 8m in [x1,x2).
import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); NMAX=int(float(sys.argv[3])); cls=sys.argv[4]; out=sys.argv[5]
Q=np.array([p for p in primerange(x1,x2) if (p%8==1 if cls=='8' else p%4==1)]); N=len(Q); xc=math.sqrt(x1*x2)
tabs={}
for p in Q:
    t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p)**2)%p]=1; tabs[int(p)]=t
S=np.zeros(NMAX+1,dtype=np.int32); P=np.zeros(NMAX+1,dtype=np.int16)
SEG=250_000
for lo in range(1,NMAX+1,SEG):
    hi=min(lo+SEG,NMAX+1); n=np.arange(lo,hi)
    acc=np.zeros(hi-lo,dtype=np.int32); pc=np.zeros(hi-lo,dtype=np.int16)
    for p in Q:
        x=tabs[int(p)][n%p]; acc+=x; pc+=(x!=0)
    S[lo:hi]=acc; P[lo:hi]=pc
np.savez_compressed(out,S=S,P=P,Q=Q,xc=xc,N=N)
print('cell [%d,%d) class %s: N=%d xc=%.1f NMAX=%d'%(x1,x2,cls,N,xc,NMAX))
