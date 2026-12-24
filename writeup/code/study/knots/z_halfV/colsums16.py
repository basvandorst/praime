# Column sums S_n = sum_{p in cell} (n/p) for all n <= NMAX, cell = primes p = 1 mod 8 in [x1, x2); plus 16 prime-group partial sums for n <= NG.
import sys, math, numpy as np, time; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); NMAX=int(float(sys.argv[3])); NG=int(float(sys.argv[4])); out=sys.argv[5]
Q=np.array([p for p in primerange(x1,x2) if p%8==1]); N=len(Q); xc=math.sqrt(x1*x2)
tabs=[]
for p in Q:
    t=-np.ones(int(p),dtype=np.int8); t[0]=0; t[(np.arange(1,p,dtype=np.int64)**2)%p]=1; tabs.append(t)
S=np.zeros(NMAX+1,dtype=np.int32); P=np.zeros(NMAX+1,dtype=np.int16); SG=np.zeros((16,NG+1),dtype=np.int32)
SEG=200_000; t0=time.time()
for lo in range(1,NMAX+1,SEG):
    hi=min(lo+SEG,NMAX+1); n=np.arange(lo,hi,dtype=np.int64)
    acc=np.zeros(hi-lo,dtype=np.int32); pc=np.zeros(hi-lo,dtype=np.int16)
    grp=(lo<=NG)
    if grp: g_acc=np.zeros((16,hi-lo),dtype=np.int32)
    for i,p in enumerate(Q):
        x=tabs[i][n%int(p)]; acc+=x; pc+=(x!=0)
        if grp: g_acc[i%16]+=x
    S[lo:hi]=acc; P[lo:hi]=pc
    if grp:
        h2=min(hi,NG+1); SG[:,lo:h2]=g_acc[:,:h2-lo]
    if (lo//SEG)%10==0: print('seg %d/%d  %.0fs'%(lo//SEG,NMAX//SEG,time.time()-t0),flush=True)
np.savez_compressed(out,S=S,P=P,SG=SG,Q=Q,xc=xc,N=N,NG=NG)
print('cell [%d,%d) 1 mod 8: N=%d xc=%.1f NMAX=%d NG=%d  %.0fs'%(x1,x2,N,xc,NMAX,NG,time.time()-t0))
