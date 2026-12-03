"""
RC21: find smooth relations by LATTICE REDUCTION (Schnorr-style) -- can it beat sieving?
Lattice rows i=1..n: [C*round(ln p_i)] ++ e_i (identity). LLL-reduce. CVP (Babai) toward target
[C*round(ln(kN))] ++ 0 gives small signed exponents a_i with prod p_i^{a_i} ~ kN.
Then u=prod_{a_i>0} p^{a_i} (FB-smooth) satisfies u == e (mod N), e=u-round(u/N)*N small; if e is B-smooth we get
a relation prod p^{u_exp} == prod p^{e_exp} (mod N). Collect, solve over GF(2), gcd -> factor. No sieve.
"""
import math, random
from math import isqrt, gcd, log
from fractions import Fraction
from sympy import primerange, isprime, factorint

# ---------------- LLL (integer basis, float Gram-Schmidt; standard fast LLL) ----------------
def lll(B, delta=0.75):
    B=[[float(x) for x in row] for row in B]      # work in floats; entries stay integral-valued
    Bint=[[int(round(x)) for x in row] for row in B]
    n=len(B); dim=len(B[0])
    def dot(u,v): return sum(u[i]*v[i] for i in range(len(u)))
    Bs=[[0.0]*dim for _ in range(n)]; mu=[[0.0]*n for _ in range(n)]; Bn=[0.0]*n
    def gs():
        for i in range(n):
            Bs[i]=[float(Bint[i][t]) for t in range(dim)]
            for j in range(i):
                mu[i][j]=dot([float(x) for x in Bint[i]],Bs[j])/Bn[j] if Bn[j]>0 else 0.0
                for t in range(dim): Bs[i][t]-=mu[i][j]*Bs[j][t]
            Bn[i]=dot(Bs[i],Bs[i])
    gs()
    k=1
    while k<n:
        for j in range(k-1,-1,-1):
            if abs(mu[k][j])>0.5:
                q=round(mu[k][j])
                for t in range(dim): Bint[k][t]-=q*Bint[j][t]
                gs()
        if Bn[k] >= (delta-mu[k][k-1]**2)*Bn[k-1]:
            k+=1
        else:
            Bint[k],Bint[k-1]=Bint[k-1],Bint[k]
            gs(); k=max(k-1,1)
    return Bint

def babai(Breduced, target):
    # nearest-plane on reduced basis (float GS for speed)
    n=len(Breduced)
    def dot(u,v): return sum(a*b for a,b in zip(u,v))
    Bs=[];
    for i in range(n):
        bi=[float(x) for x in Breduced[i]]
        for j in range(i):
            muij=dot([float(x) for x in Breduced[i]],Bs[j])/dot(Bs[j],Bs[j])
            bi=[bi[k]-muij*Bs[j][k] for k in range(len(bi))]
        Bs.append(bi)
    b=[float(x) for x in target]; coeff=[0]*n
    for i in range(n-1,-1,-1):
        c=dot(b,Bs[i])/dot(Bs[i],Bs[i]); ci=round(c)
        coeff[i]=ci
        b=[b[k]-ci*float(Breduced[i][k]) for k in range(len(b))]
    # lattice vector = sum coeff_i * Breduced[i]
    vec=[0]*len(target)
    for i in range(n):
        for k in range(len(target)): vec[k]+=coeff[i]*Breduced[i][k]
    return vec

def smooth(n, primes):
    n=abs(n)
    if n==0: return None
    f={}
    for p in primes:
        if n%p==0:
            e=0
            while n%p==0: n//=p; e+=1
            f[p]=e
        if n==1: break
    return f if n==1 else None

def run(N, n_primes=24, C=10**7, kmax=400, verbose=True):
    import itertools as _it
    primes=list(_it.islice(primerange(2, 10**6), n_primes))  # first n primes
    logs=[round(C*math.log(p)) for p in primes]
    n=len(primes)
    B=[[logs[i]]+[1 if j==i else 0 for j in range(n)] for i in range(n)]
    Bred=lll(B)
    relations=[]   # each: dict prime->exp representing prod p^exp == 1 (mod N)
    tries=0; hits=0; esizes=[]
    pset=primes
    for k in range(1,kmax+1):
        tries+=1
        target=[round(C*math.log(k*N))]+[0]*n
        vec=babai(Bred, target)
        a=vec[1:]   # exponents a_i
        if all(x==0 for x in a): continue
        # u = prod p^{a_i>0}, and the implied value V=prod p^{a_i} (rational) ~ kN
        u=1; uexp={}
        for i,ai in enumerate(a):
            if ai>0: u*=primes[i]**ai; uexp[primes[i]]=uexp.get(primes[i],0)+ai
        if u<=1: continue
        # e = u mod N centered
        e = u % N
        if e> N//2: e-=N
        esizes.append(math.log2(abs(e)) if e!=0 else 0)
        fe=smooth(e, pset)
        if fe is not None:
            hits+=1
            # relation: u == e (mod N) -> prod p^{uexp} * prod p^{-feexp} == 1 (mod N); include sign
            rel=dict(uexp)
            if e<0: rel[-1]=rel.get(-1,0)+1
            for p,ex in fe.items(): rel[p]=rel.get(p,0)-ex
            relations.append(rel)
    if verbose:
        import statistics
        print(f"  N={N} ({N.bit_length()}b) n_primes={n}: CVP tries={tries} smooth-e hits={hits} "
              f"({100*hits/max(1,tries):.1f}%)  median log2|e|={statistics.median(esizes):.1f} (vs log2 N={math.log2(N):.1f})")
    # GF(2): find subset with all-even exponents -> x^2==1 mod N
    f=solve(relations, N)
    return f, hits, tries

def solve(relations, N):
    idx={}
    for r in relations:
        for p in r: idx.setdefault(p, len(idx))
    m=len(relations)
    def mask(r):
        mm=0
        for p,e in r.items():
            if e&1: mm|=1<<idx[p]
        return mm
    rows=[(mask(r)<<m)|(1<<i) for i,r in enumerate(relations)]
    piv={}
    for r in rows:
        cur=r; hp=cur>>m
        while hp:
            l=hp.bit_length()-1
            if l in piv: cur^=piv[l]; hp=cur>>m
            else: piv[l]=cur; break
    for r in rows:
        cur=r; hp=cur>>m
        while hp:
            l=hp.bit_length()-1
            if l in piv and piv[l]!=cur: cur^=piv[l]; hp=cur>>m
            else: break
        if (cur>>m)==0:
            sub=cur&((1<<m)-1)
            if not sub: continue
            ids=[i for i in range(m) if (sub>>i)&1]
            tot={}
            for i in ids:
                for p,e in relations[i].items(): tot[p]=tot.get(p,0)+e
            x=1; ok=True
            for p,e in tot.items():
                if e&1: ok=False;break
                if p==-1: continue
                x=x*pow(p,e//2,N)%N
            if not ok: continue
            for c in (gcd(x-1,N),gcd(x+1,N)):
                if 1<c<N: return c
    return None

if __name__=="__main__":
    rng=random.Random(11)
    def rp(b):
        while True:
            x=rng.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x
    print("== RC21: lattice (Schnorr-style) smooth-relation finding -- yield & e-size scaling ==")
    for bits in (12,16,20,24,28):
        N=rp(bits)*rp(bits)
        f,hits,tries=run(N, n_primes=32, C=10**9, kmax=3000)
        ok=bool(f and N%f==0)
        print(f"  -> {2*bits}-bit N: factor={f} OK={ok}  yield={hits}/{tries}={100*hits/tries:.2f}%\n", flush=True)
    print("P21 test: does hit-rate hold and does median|e| stay << N as N grows? (else lattice loses to sieve)")
