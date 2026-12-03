import math, random
from math import gcd, isqrt
from collections import Counter, defaultdict

def rprime_G(N):
    r = round(N ** (1/3)); sN=math.sqrt(N); Q0,Q1=sN,2*sN
    valid=defaultdict(set)
    amax=isqrt(r)+1
    for a in range(1, amax):
        bmin=max(a, int(0.8*a))
        bmax=min(r//a, int(4.4*a)+1)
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
            valid[a].add(b)
    byG=defaultdict(list)
    for a,bs in valid.items():
        for b in bs:
            if (b+1) in bs:
                g1=isqrt(4*a*b*N); g1+=(g1*g1<4*a*b*N)
                g2=isqrt(4*a*(b+1)*N); g2+=(g2*g2<4*a*(b+1)*N)
                byG[g2-g1].append((a,b))
    if not byG: return None
    Gbest,cluster=max(byG.items(), key=lambda kv: len(kv[1]))
    rp=len(cluster); cl=sorted(cluster)
    das=[cl[i+1][0]-cl[i][0] for i in range(len(cl)-1)]
    dbs=[cl[i+1][1]-cl[i][1] for i in range(len(cl)-1)]
    stepc=Counter((da,db) for da,db in zip(das,dbs))
    (dq,dp),_=stepc.most_common(1)[0]
    # delta on the cluster (take first point)
    a0,b0=cl[0]
    delta=2*b0-dp*a0 if dp else None
    return dict(rp=rp,G=Gbest,step=(dq,dp),p=dp,delta=delta,r=r,cluster=cl)

def cf(Dnum, Dden_times, nmax=40):
    # continued fraction of sqrt(M) where M=Dnum (integer), classic a0,(period)
    # returns list of partial quotients (up to nmax)
    M=Dnum
    a0=isqrt(M)
    if a0*a0==M: return [a0]
    res=[a0]; m,d,a=0,1,a0
    for _ in range(nmax):
        m=d*a-m
        d=(M-m*m)//d
        a=(a0+m)//d
        res.append(a)
    return res

def convergent_denoms(pq, upto):
    # denominators of convergents from partial quotients pq, stop when >upto
    h0,h1=1,pq[0]  # not needed
    k_prev,k=0,1   # denominators: q_{-1}=0,q_0=1
    denoms=[1]
    for a in pq[1:]:
        k_prev,k = k, a*k+k_prev
        denoms.append(k)
        if k>upto*4: break
    return denoms

def dist_to_int_sq(M):
    # distance of sqrt(M) to nearest integer, and 1/dist, via integers
    s=isqrt(M)
    low=M-s*s           # sqrt-s  ~ low/(2s)
    high=(s+1)*(s+1)-M  # (s+1)-sqrt ~ high/(2s)
    if low<=high:
        num=low; near=s
    else:
        num=high; near=s+1
    # dist ~ num/(2*near)  (approx)
    if num==0: return 0.0, float('inf'), near
    dist=num/(2*near)
    return dist, 1.0/dist, near

print("%-14s %4s %3s %8s %8s %10s %12s %s" % (
    "N","rp","p","Nroot6","1/||a||","G","CF(sqrt2pN)","conv<=Nr6"))
def run(N,label=""):
    res=rprime_G(N)
    if res is None:
        print("%-14s  no cluster" % (f"{N:.3e}{label}")); return
    p=res['p']; rp=res['rp']
    M=2*p*N
    pq=cf(M,1,40)
    nroot6=N**(1/6)
    denoms=convergent_denoms(pq, nroot6)
    conv_below=[d for d in denoms if d<=nroot6]
    dist,inv,near=dist_to_int_sq(M)
    print("%-14s %4d %3d %8.1f %8.1f %10d  %-18s %s" % (
        f"{N:.2e}{label}", rp, p, nroot6, inv, res['G'],
        str(pq[:8]), str(conv_below[-6:])))

for e in range(9,22):
    run(10**e)
print("--- randoms (null) ---")
random.seed(7)
for e in [12,14,16,18,20]:
    N=random.randrange(10**e, 10**(e+1))
    run(N, "R")
