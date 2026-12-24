# Column sums S_n = sum_{p in cell} (n/p) for n <= NMAX; 16 prime-group partial sums for n <= NG (int16). Outer loop over primes.
import sys, math, numpy as np, time; from sympy import primerange
x1=int(sys.argv[1]); x2=int(sys.argv[2]); cls=sys.argv[3]; frac=float(sys.argv[4]); out=sys.argv[5]
xc=math.sqrt(x1*x2); NMAX=int(9.2*xc)+1; NG=int(float(sys.argv[6])*xc)+1 if len(sys.argv)>6 else int(3.0*xc)+1
Q=np.array([p for p in primerange(x1,x2) if (cls=='all' or p%8==int(cls))])
if frac<1: rng=np.random.default_rng(11); Q=np.sort(rng.choice(Q,int(round(frac*len(Q))),replace=False))
N=len(Q); S=np.zeros(NMAX+1,dtype=np.int32); P=np.zeros(NMAX+1,dtype=np.int16); SG=np.zeros((16,NG+1),dtype=np.int16)
t0=time.time(); SEG=2_000_000; n_all=np.arange(NMAX+1,dtype=np.int64)
for i,p in enumerate(Q):
    p=int(p); t=-np.ones(p,dtype=np.int8); t[0]=0; t[(np.arange(1,p,dtype=np.int64)**2)%p]=1
    for lo in range(0,NMAX+1,SEG):
        hi=min(lo+SEG,NMAX+1); x=t[n_all[lo:hi]%p]; S[lo:hi]+=x; P[lo:hi]+=(x!=0)
        if lo<=NG: h2=min(hi,NG+1); SG[i%16,lo:h2]+=x[:h2-lo]
    if i%500==0: print('prime %d/%d %.0fs'%(i,N,time.time()-t0),flush=True)
np.savez_compressed(out,S=S,P=P,SG=SG,Q=Q,xc=xc,N=N,NG=NG)
print('cell [%d,%d) %s frac=%.3f: N=%d xc=%.1f NMAX=%d NG=%d %.0fs'%(x1,x2,cls,frac,N,xc,NMAX,NG,time.time()-t0))
