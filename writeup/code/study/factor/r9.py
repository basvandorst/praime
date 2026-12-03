import math
from math import gcd, isqrt
from collections import Counter, defaultdict

def rprime_G(N):
    r = round(N ** (1/3)); sN=math.sqrt(N); Q0,Q1=sN,2*sN
    valid=defaultdict(set)
    for a in range(1, isqrt(r)+1):
        for b in range(a, r//a + 1):
            if gcd(a,b)!=1 or not (0.8*a <= b <= 4.4*a): continue
            k=a*b
            if 16*k<=r: continue
            x0=isqrt(4*k*N); x0 += (x0*x0<4*k*N)
            disc=(x0+1)**2-4*a*b*N
            if disc<0: continue
            lo=((x0+1)-math.sqrt(disc))/(2*a); hi=((x0+1)+math.sqrt(disc))/(2*a)
            if hi<Q0 or lo>Q1: continue
            valid[a].add(b)
    byG=defaultdict(list)
    for a,bs in valid.items():
        for b in bs:
            if (b+1) in bs:                      # both (a,b),(a,b+1) are candidates
                g1=isqrt(4*a*b*N); g1+=(g1*g1<4*a*b*N)
                g2=isqrt(4*a*(b+1)*N); g2+=(g2*g2<4*a*(b+1)*N)
                byG[g2-g1].append((a,b))
    Gbest,cluster=max(byG.items(), key=lambda kv: len(kv[1]))
    rp=len(cluster); cl=sorted(cluster)
    das=[cl[i+1][0]-cl[i][0] for i in range(len(cl)-1)]
    dbs=[cl[i+1][1]-cl[i][1] for i in range(len(cl)-1)]
    stepc=Counter((da,db) for da,db in zip(das,dbs))
    (dq,dp),_=stepc.most_common(1)[0]
    return rp, Gbest, (dq,dp), (abs(dq) if dq else 0), r

print("%12s %9s %4s %11s %12s %4s %9s %7s" % ("N","r","rp","G*","stap(da,db)","q","N^1/6","rp*q"))
Ns=[10**9,10**10,10**11,10**12,10**13,10**14,10**15,10**16,10**18,
    10**12+7, 7*10**12+3, 10**13+37, 3*10**14+1]
for N in Ns:
    rp,G,step,q,r=rprime_G(N)
    print("%12.3e %9d %4d %11d %12s %4d %9.1f %7d" % (N,r,rp,G,str(step),q,N**(1/6),rp*q))
