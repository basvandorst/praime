import math, random
from math import gcd, isqrt
from collections import Counter, defaultdict

def winner(N):
    r = round(N ** (1/3)); sN=math.sqrt(N); Q0,Q1=sN,2*sN
    valid=defaultdict(set); amax=isqrt(r)+1
    for a in range(1, amax):
        bmin=max(a,int(0.8*a)); bmax=min(r//a,int(4.4*a)+1)
        for b in range(bmin,bmax+1):
            if not(0.8*a<=b<=4.4*a) or gcd(a,b)!=1: continue
            k=a*b
            if 16*k<=r: continue
            x0=isqrt(4*k*N); x0+=(x0*x0<4*k*N)
            disc=(x0+1)**2-4*a*b*N
            if disc<0: continue
            s=math.sqrt(disc); lo=((x0+1)-s)/(2*a); hi=((x0+1)+s)/(2*a)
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
    G,cl=max(byG.items(),key=lambda kv:len(kv[1])); cl=sorted(cl)
    das=[cl[i+1][0]-cl[i][0] for i in range(len(cl)-1)]
    dbs=[cl[i+1][1]-cl[i][1] for i in range(len(cl)-1)]
    (dq,dp),_=Counter(zip(das,dbs)).most_common(1)[0]
    a0,b0=cl[0]
    return dict(rp=len(cl),G=G,p=dp,q=dq,a0=a0,b0=b0,delta=2*b0-dp*a0)

def frac(x): return x-math.floor(x)
def ndist(x):  # distance to nearest integer (needs precision -> use mpmath-free high prec via isqrt)
    f=frac(x); return min(f,1-f)

def hp_sqrt_frac(M):
    # fractional part of sqrt(M) to high precision via integer sqrt scaling
    scale=10**30
    r=isqrt(M*scale*scale)
    # sqrt(M) = r/scale approx
    intpart=isqrt(M)
    fr=(r - intpart*scale)/scale
    return fr  # in [0,1)

def predictors(N,p):
    # theta = frac(2 sqrt(2pN)); need high precision
    M2=2*p*N
    # 2*sqrt(M2) fractional part: = frac(sqrt(4*M2))
    th=hp_sqrt_frac(4*M2); dth=min(th,1-th)
    # Gamma = sqrt(2N/p) -> frac(sqrt(2N*p)/p)? 2N/p not integer. use sqrt(2N/p)=sqrt(2Np)/p
    g=math.sqrt(2*N/p); fg=frac(g); dg=min(fg,1-fg)
    # high-prec frac(sqrt(2N/p)): sqrt(2Np)/p
    sp=hp_sqrt_frac(2*N*p)  # frac(sqrt(2Np)), not /p -> recompute properly
    # better: compute sqrt(2N/p) via isqrt of (2N*K^2//p)
    K=10**30
    val=isqrt((2*N*K*K)//p)
    ip=isqrt(2*N//p)
    fg2=(val-ip*K)/K; dg2=min(fg2,1-fg2)
    D=2*min(dth,dg2)
    return dth,dg2,D

print("%-11s %4s %3s %5s %8s %8s %8s %8s"%("N","rp","p","delta","dtheta","dGamma","1/D","1/dth"))
def run(N,lab=""):
    w=winner(N)
    if not w: print("%-11s no"%f"{N:.2e}"); return
    p=w['p']; dth,dg,D=predictors(N,p)
    invD=1/D if D>0 else float('inf')
    print("%-11s %4d %3d %5d %8.4f %8.4f %8.1f %8.1f"%(
        f"{N:.2e}{lab}",w['rp'],p,w['delta'],dth,dg,invD,1/dth if dth>0 else 9e9))
for e in range(9,24): run(10**e)
print("--- randoms ---")
random.seed(11)
for e in [10,11,13,15,17,19,21]:
    run(random.randrange(10**e,10**(e+1)),"R")
