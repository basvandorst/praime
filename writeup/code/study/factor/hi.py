import math, random
from math import gcd, isqrt
from collections import defaultdict

def rprime(N):
    # lean: stream per-a, keep only one a's valid-b list at a time
    r = round(N ** (1/3)); sN=math.sqrt(N); Q0,Q1=sN,2*sN
    amax=isqrt(r)+1
    byG=defaultdict(int)
    for a in range(1, amax):
        bmin=max(a, int(0.8*a)); bmax=min(r//a, int(4.4*a)+1)
        bs=[]
        for b in range(bmin, bmax+1):
            if not (0.8*a <= b <= 4.4*a): continue
            if gcd(a,b)!=1: continue
            k=a*b
            if 16*k<=r: continue
            x0=isqrt(4*k*N); x0 += (x0*x0<4*k*N)
            disc=(x0+1)**2-4*a*b*N
            if disc<0: continue
            s=math.sqrt(disc)
            lo=((x0+1)-s)/(2*a); hi=((x0+1)+s)/(2*a)
            if hi<Q0 or lo>Q1: continue
            bs.append(b)
        bset=set(bs)
        for b in bs:
            if (b+1) in bset:
                g1=isqrt(4*a*b*N); g1+=(g1*g1<4*a*b*N)
                g2=isqrt(4*a*(b+1)*N); g2+=(g2*g2<4*a*(b+1)*N)
                byG[g2-g1]+=1
    return max(byG.values()) if byG else 0

import sys
for e in [int(x) for x in sys.argv[1:]]:
    N=10**e; print("1e%d rp=%d"%(e,rprime(N)), flush=True)
