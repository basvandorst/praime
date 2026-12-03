"""
RC19b: rigorous version. Does active large-prime DESCENT factor N, and does its WORK beat plain QS as N grows?
Three methods, matched N, 'work' = number of Q(x) factorizations (fair: all use factorint per candidate):
  PLAIN   : keep only fully-B-smooth relations (large primes discarded). classic QS.
  LP-PASS : keep relations with large primes <= lp_bound as extra matrix columns (passive large-prime variation).
  DESCENT : seed like LP-PASS, then ACTIVELY special-q split every distinct large prime (recurse) to force closure.
All build the SAME GF(2) congruence-of-squares (FB + large primes as columns) and must actually factor N (verified).
"""
import math, random
from math import isqrt, gcd
from sympy import factorint, isprime, sqrt_mod

def make_N(bits, seed):
    rng=random.Random(seed)
    def rp(b):
        while True:
            x=rng.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x
    return rp(bits)*rp(bits)

def relation(x, m, N, B, lp_bound):
    """Return (Aval, factdict) if Q(x) is B-smooth-with-large-primes<=lp_bound, else None. factdict incl -1."""
    Q=(x+m)**2 - N
    if Q==0: return None
    fact={}; val=Q
    if val<0: fact[-1]=1; val=-val
    f=factorint(val)
    large=[p for p in f if p>B]
    if large and max(large)>lp_bound: return None
    for p,e in f.items(): fact[p]=fact.get(p,0)+e
    return ((x+m)%N, fact)

def gf2_solve(relations, N):
    """relations: list of (Aval, factdict). Build GF(2) matrix over all primes (incl -1), find factor."""
    idx={}
    for _,f in relations:
        for p in f: idx.setdefault(p, len(idx))
    def mask(f):
        mm=0
        for p,e in f.items():
            if e&1: mm|=(1<<idx[p])
        return mm
    rows=[(mask(f)<<len(relations))|(1<<i) for i,(_,f) in enumerate(relations)]
    piv={}
    for r in rows:
        cur=r; hp=cur>>len(relations)
        while hp:
            lead=hp.bit_length()-1
            if lead in piv: cur^=piv[lead]; hp=cur>>len(relations)
            else: piv[lead]=cur; break
    m=len(relations)
    for r in rows:
        cur=r; hp=cur>>m
        while hp:
            lead=hp.bit_length()-1
            if lead in piv and piv[lead]!=cur: cur^=piv[lead]; hp=cur>>m
            else: break
        if (cur>>m)==0:
            sub=cur&((1<<m)-1)
            if not sub: continue
            ids=[i for i in range(m) if (sub>>i)&1]
            X=1; tot={}
            for i in ids:
                A,f=relations[i]; X=X*A%N
                for p,e in f.items(): tot[p]=tot.get(p,0)+e
            Y=1; ok=True
            for p,e in tot.items():
                if e&1: ok=False;break
                if p==-1: continue
                Y=Y*pow(p,e//2,N)%N
            if not ok: continue
            for c in (gcd(X-Y,N),gcd(X+Y,N)):
                if 1<c<N: return c
    return None

def run_plain(N,B,X):
    m=isqrt(N)+1; rels=[]; work=0
    x=1
    while x<X:
        work+=1
        r=relation(x,m,N,B,B)   # lp_bound=B => fully smooth only
        if r:
            rels.append(r)
            if len(rels)>=30 and len(rels)%25==0:
                f=gf2_solve(rels,N)
                if f: return f, work, len(rels)
        x+=1
    f=gf2_solve(rels,N) if rels else None
    return f, work, len(rels)

def run_lp_pass(N,B,lp_bound,X):
    m=isqrt(N)+1; rels=[]; work=0
    x=1
    while x<X:
        work+=1
        r=relation(x,m,N,B,lp_bound)
        if r: rels.append(r)
        x+=1
        # try to close periodically
        if len(rels)>=50 and len(rels)%50==0:
            f=gf2_solve(rels,N)
            if f: return f, work, len(rels)
    f=gf2_solve(rels,N) if rels else None
    return f, work, len(rels)

def run_descent(N,B,lp_bound,seed_n,budget_per_q,max_levels):
    m=isqrt(N)+1; rels=[]; work=0; distinct=set(); x=1
    while len(rels)<seed_n and x<4_000_000:
        work+=1
        r=relation(x,m,N,B,lp_bound)
        if r:
            rels.append(r)
            for p in r[1]:
                if p>B: distinct.add(p)
        x+=1
    processed=set(); frontier=set(distinct)
    for level in range(max_levels):
        newp=set()
        for q in list(frontier):
            if q in processed: continue
            processed.add(q)
            try: rt=sqrt_mod(N%q,q)
            except Exception: rt=None
            if rt is None: continue
            found=False
            for s in (rt,q-rt):
                x0=(s-m)%q
                for t in range(budget_per_q):
                    xx=x0+t*q
                    if xx<=0: continue
                    work+=1
                    r=relation(xx,m,N,B,lp_bound)
                    if r and q in r[1]:
                        others=[p for p in r[1] if p>B and p!=q]
                        if all(p<q for p in others):
                            rels.append(r)
                            for p in others: newp.add(p)
                            found=True; break
                if found: break
        frontier=set(p for p in newp if p not in processed)
        distinct|=newp
        if not frontier: break
    f=gf2_solve(rels,N)
    return f, work, len(rels), len(distinct)

if __name__=="__main__":
    print("== RC19b: descent vs plain QS vs passive large-prime, WORK (#factorizations) to factor N ==")
    print(f"  {'bits':>4} {'B':>5} | {'PLAIN work':>11} {'ok':>3} | {'LP-PASS work':>12} {'ok':>3} | {'DESCENT work':>12} {'ok':>3}")
    for bits,B,lpb in [(20,60,1<<16),(24,120,1<<18),(28,200,1<<20)]:
        N=make_N(bits, 100+bits)
        fp,wp,_=run_plain(N,B,1_500_000)
        fl,wl,_=run_lp_pass(N,B,lpb,1_500_000)
        fd,wd,_,_=run_descent(N,B,lpb,seed_n=60,budget_per_q=3000,max_levels=8)
        ok=lambda f: bool(f and N%f==0)
        print(f"  {2*bits:>4} {B:>5} | {wp:>11} {str(ok(fp)):>3} | {wl:>12} {str(ok(fl)):>3} | {wd:>12} {str(ok(fd)):>3}",
              flush=True)
