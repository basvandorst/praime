# Column sums S_n = sum_{p in sub-cell} (n/p), n <= NMAX, for primes p = c (mod 8) in [x1, x2) split into NSUB geometric sub-cells.
import sys, math, numpy as np; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); NMAX=int(float(sys.argv[3])); c=int(sys.argv[4]); NSUB=int(sys.argv[5]); out=sys.argv[6]
Q=np.array([p for p in primerange(x1,x2) if p%8==c]); N=len(Q)
edges=x1*(x2/x1)**(np.arange(NSUB+1)/NSUB); sub=np.digitize(Q,edges)-1; sub=np.clip(sub,0,NSUB-1)
xs=np.sqrt(edges[:-1]*edges[1:]); Ns=np.bincount(sub,minlength=NSUB)
S=np.zeros((NSUB,NMAX+1),dtype=np.int16); P=np.zeros((NSUB,NMAX+1),dtype=np.int16)
tabs={int(p):None for p in Q}
for p in Q:
    t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p)**2)%p]=1; tabs[int(p)]=t
SEG=250_000
for lo in range(1,NMAX+1,SEG):
    hi=min(lo+SEG,NMAX+1); n=np.arange(lo,hi)
    acc=np.zeros((NSUB,hi-lo),dtype=np.int16); pc=np.zeros((NSUB,hi-lo),dtype=np.int16)
    for p,s in zip(Q,sub):
        x=tabs[int(p)][n%p]; acc[s]+=x; pc[s]+=(x!=0)
    S[:,lo:hi]=acc; P[:,lo:hi]=pc
np.savez(out,S=S,P=P,Q=Q,sub=sub,xs=xs,Ns=Ns,edges=edges,xc=math.sqrt(x1*x2),N=N)
print('cell [%d,%d) class %d mod 8: N=%d, sub-cells %s (edges %s), NMAX=%d'%(x1,x2,c,N,Ns.tolist(),np.round(edges).astype(int).tolist(),NMAX))
