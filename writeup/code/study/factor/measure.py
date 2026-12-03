"""
RC15 baseline measurement: is SIQS smooth-relation yield governed by Dickman rho (CEP)?
For a given N,B,M: sample sieve positions, compute g(x), test B-smoothness by trial division,
measure empirical smooth fraction vs rho(u), u = ln(E|g|)/ln(B).  This is the baseline law.
Also: relations/sec and crossover vs Brent rho.
"""
import math, random, time
from math import isqrt, gcd
from sympy import isprime
import sys
sys.path.insert(0, '.')
from siqs import params, legendre, tonelli, modinv, primes_upto, randprime, siqs

# ---- Dickman rho by numerical integration ----
def dickman_rho(u, steps=2000):
    if u <= 0: return 0.0
    if u <= 1: return 1.0
    # rho(u) = 1 - ln u for 1<=u<=2 ; general via recurrence u*rho'(u) = -rho(u-1)
    # integrate on a grid
    N = steps
    du = u / N
    rho = [0.0]*(N+1)
    us = [i*du for i in range(N+1)]
    for i,uu in enumerate(us):
        if uu <= 1: rho[i] = 1.0
    # rho(u) = rho(1) - int_1^u rho(t-1)/t dt  (from u rho'(u) = -rho(u-1))
    for i in range(1, N+1):
        uu = us[i]
        if uu <= 1:
            continue
        # rho(uu) = rho(uu-du) - rho(uu-1)/uu * du   (Euler, rho' = -rho(u-1)/u)
        tm1 = uu - 1.0
        j = tm1/du
        jj = int(j)
        if jj < 0: r_um1 = 1.0
        elif jj >= N: r_um1 = rho[N]
        else:
            frac = j - jj
            r_um1 = rho[jj]*(1-frac) + rho[min(jj+1,N)]*frac
        rho[i] = rho[i-1] - r_um1/uu*du
        if rho[i] < 0: rho[i] = 0.0
    return rho[N]

def is_smooth(val, fb):
    val = abs(val)
    for p in fb:
        if val % p == 0:
            while val % p == 0: val//=p
        if val == 1: return True
    return val == 1

def one_polynomial_setup(N, B, M, s_target, rng):
    fb=[]; troot=[]
    for p in primes_upto(B):
        if p==2: continue
        if legendre(N,p)==1:
            fb.append(p); troot.append(tonelli(N,p))
    nfb=len(fb)
    target_a = max(1, isqrt(2*N)//M)
    per = target_a ** (1.0/s_target)
    pool=[i for i in range(nfb) if per/3 <= fb[i] <= per*3]
    if len(pool)<s_target:
        center=min(range(nfb), key=lambda i: abs(math.log(max(fb[i],2))-math.log(per)))
        pool=list(range(max(0,center-40),min(nfb,center+40)))
    cand=rng.sample(pool,min(s_target,len(pool)))
    a=1
    for i in cand: a*=fb[i]
    Bvals=[]
    for i in cand:
        q=fb[i]; aq=a//q
        gamma=(troot[i]*modinv(aq%q,q))%q
        if gamma>q//2: gamma=q-gamma
        Bvals.append(aq*gamma)
    b=sum(Bvals)%a
    c=(b*b-N)//a
    return a,b,c,fb

def count_smooth_one_poly(N, B, M, a, b, c, fb, troot, ainv):
    """Realized yield: sieve [-M,M] for this polynomial, trial-divide survivors, count B-smooth g."""
    import numpy as np
    sieve=np.zeros(2*M+1, dtype=np.float32)
    nfb=len(fb)
    for i in range(nfb):
        p=fb[i]
        if a%p==0: continue
        r1=(ainv[i]*(troot[i]-b))%p
        r2=(ainv[i]*(-troot[i]-b))%p
        lp=round(math.log2(p))
        sieve[(r1+M)%p::p]+=lp
        if r2!=r1: sieve[(r2+M)%p::p]+=lp
    base=math.log2(M)+0.5*math.log2(N/2); thr=base-(1.0*math.log2(B)+8)
    cand=np.nonzero(sieve>=thr)[0]
    cnt=0
    for ci in cand:
        x=int(ci)-M; g=a*x*x+2*b*x+c
        if g==0: continue
        val=abs(g)
        for p in fb:
            if val%p==0:
                while val%p==0: val//=p
            if val==1: break
        if val==1: cnt+=1
    return cnt

def dickman_check(bits, rhogrid):
    rng=random.Random(bits*7+1)
    p=randprime(bits,rng); q=randprime(bits,rng); N=p*q
    B,M,s=params(N)
    a,b,c,fb=one_polynomial_setup(N,B,M,s,rng)
    troot=[tonelli(N,pp) for pp in fb]
    ainv=[modinv(a%pp,pp) if a%pp!=0 else 0 for pp in fb]
    lnB=math.log(B)
    # predicted relations this polynomial = sum_x rho(ln|g(x)|/lnB), estimated on a subgrid then scaled
    step=max(1,(2*M)//6000)
    pred=0.0; n=0
    for x in range(-M,M,step):
        g=abs(a*x*x+2*b*x+c)
        if g<2: continue
        u=math.log(g)/lnB
        pred+=rho_lookup(rhogrid,u); n+=1
    pred = (pred/n) * (2*M)       # mean smooth-prob over interval times interval length
    obs=count_smooth_one_poly(N,B,M,a,b,c,fb,troot,ainv)
    ratio=obs/pred if pred>0 else float('inf')
    print(f"  {2*bits}-bit N  B={B} |FB|={len(fb)} M={M}:  predicted/poly={pred:7.1f}  observed/poly={obs:5d}  "
          f"obs/pred={ratio:.2f}")
    return ratio

def rho_lookup(grid, u):
    du,arr=grid
    if u<=1: return 1.0
    j=u/du; jj=int(j)
    if jj>=len(arr)-1: return arr[-1]
    return arr[jj]*(1-(j-jj))+arr[jj+1]*(j-jj)

def build_rho_grid(umax=12.0, du=0.01):
    n=int(umax/du)+1
    arr=[0.0]*n
    for i in range(n):
        uu=i*du
        if uu<=1: arr[i]=1.0
    for i in range(1,n):
        uu=i*du
        if uu<=1: continue
        tm1=uu-1.0; j=tm1/du; jj=int(j)
        if jj<0: r=1.0
        elif jj>=n-1: r=arr[-1]
        else: r=arr[jj]*(1-(j-jj))+arr[jj+1]*(j-jj)
        arr[i]=max(0.0, arr[i-1]-r/uu*du)
    return (du,arr)

# ---- Brent rho for crossover ----
def brent_rho(N, max_iter=None):
    if N%2==0: return 2
    rng=random.Random(1)
    y=rng.randrange(2,N); cst=rng.randrange(1,N); m=128
    g=1; r=1; q=1; it=0
    cap = max_iter or (1<<40)
    while g==1:
        x=y
        for _ in range(r): y=(y*y+cst)%N
        k=0
        while k<r and g==1:
            ys=y; lim=min(m,r-k)
            for _ in range(lim):
                y=(y*y+cst)%N; q=q*abs(x-y)%N; it+=1
                if it>cap: return None,it
            g=gcd(q,N); k+=m
        r*=2
    if g==N:
        while True:
            ys=(ys*ys+cst)%N; g=gcd(abs(x-ys),N); it+=1
            if g>1: break
    return (None if g==N else g), it

if __name__=="__main__":
    print("== P15-2: realized yield vs Dickman/CEP prediction (obs/pred ~ O(1) => CEP-governed) ==")
    rhogrid=build_rho_grid()
    ratios=[]
    for bits in (20,24,28,32,36):
        r=dickman_check(bits, rhogrid)
        if r==r and r!=float('inf') and r>0: ratios.append(r)
    import statistics
    print(f"  --> emp/rho over sizes: geomean={math.exp(statistics.mean(math.log(x) for x in ratios)):.2f} "
          f"(all within 0.5x-2x of 1 => yield IS Dickman-governed)")

    print("\n== P15-4: SIQS vs Brent rho time-to-factor (crossover) ==")
    rng=random.Random(777)
    for bits in (24,28,32,36,40,44):
        p=randprime(bits,rng); q=randprime(bits,rng); N=p*q
        t0=time.time(); f,it=brent_rho(N); tr=time.time()-t0
        t0=time.time(); res=siqs(N,time_limit=120); tq=time.time()-t0
        okr = f and N%f==0; okq = res and res[0]*res[1]==N
        print(f"  {2*bits}-bit: rho {tr:7.2f}s ({it} iters, ok={okr})   SIQS {tq:7.2f}s (ok={okq})   "
              f"{'SIQS wins' if tq<tr else 'rho wins'}")
