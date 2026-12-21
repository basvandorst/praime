import sys,time
from s_mod24 import *
t0=time.time(); lo,hi=int(sys.argv[1]),int(sys.argv[2])
r=run(lo,hi,0.02,16,6,6,0.03)
nz=sum(int((ZS[d]<=0.02*math.pi*hi).sum()) for d in DS)
print(f"mod 24, zeros to 0.02πn, continuous run {lo}-{hi} given the primes below {lo}: {r[0]} wrong of {r[1]} candidates (spread {r[2]:.2f}{', first '+str(r[3]) if r[3] else ''}); height at the top {0.02*math.pi*hi:.0f}, zeros below it in the eight sets {nz}; primes in the range {int(SV[lo:hi+1].sum())}  [{time.time()-t0:.0f}s]")
