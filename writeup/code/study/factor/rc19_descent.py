"""
RC19: split large primes into smaller -- does a descent cascade to a factorization cheaply?
QS: Q(x)=(x+m)^2 - N == (x+m)^2 (mod N), m=ceil(sqrt N).
M1: generic prime-size structure -- is the top prime >> the rest? (does splitting q leave smaller primes?)
M2: real descent -- start from the large primes in a batch of relations, special-q split each, recurse, and
    track #relations vs #distinct large-prime unknowns. Does the system close cheaply (cascade) or proliferate?
"""
import math, random
from math import isqrt, gcd
from sympy import factorint, isprime, sqrt_mod
import sys

def make_N(bits, seed):
    rng=random.Random(seed)
    def rp(b):
        while True:
            x=rng.getrandbits(b)|(1<<(b-1))|1
            if isprime(x): return x
    return rp(bits)*rp(bits)

def M1_prime_structure(N, B, X):
    m=isqrt(N)+1
    gaps=[]; nbig=0; tot=0
    for x in range(1, X):
        Q=(x+m)**2 - N
        if Q<=1: continue
        fac=factorint(Q)
        primes=sorted(fac.keys(), reverse=True)
        tot+=1
        big=[p for p in primes if p>B]
        if not big: continue
        nbig+=1
        p1=primes[0]
        # next prime strictly below p1 (or B if none)
        p2=primes[1] if len(primes)>1 else 2
        gaps.append(math.log(p2)/math.log(p1))
    import statistics
    print(f"  M1 [{N.bit_length()}-bit, B={B}, {tot} values]: {nbig} have a prime>B.")
    if gaps:
        print(f"     log(p2)/log(p1): mean={statistics.mean(gaps):.3f} median={statistics.median(gaps):.3f} "
              f"(small => top prime dominates => splitting it leaves much smaller primes)")

def smooth_part(n, B):
    """divide out all primes <= B; return (cofactor, list_of_large_primes_with_mult_ignored)."""
    large={}
    n=abs(n)
    for p in range(2, B+1):
        if p>2 and p%2==0: continue
        if n%p==0:
            while n%p==0: n//=p
        if n==1: break
    # now n is the B-rough part; factor it (small enough here) into large primes
    if n>1:
        for q,e in factorint(n).items():
            large[q]=large.get(q,0)+e
    return large  # dict of primes>B (the "large" primes) in the B-rough part

def M2_descent(N, B, lp_bound, n_seed_relations=60, max_levels=6, budget_per_q=4000):
    """
    Collect seed relations (allow large primes up to lp_bound). Then descend: for each distinct large prime q,
    find a relation q | Q(x) with the cofactor's OTHER large primes < q and <= lp_bound; recurse on children.
    Track #relations gathered vs #distinct large-prime unknowns remaining above the factor base.
    """
    m=isqrt(N)+1
    relations=[]           # each: dict of large primes (>B) appearing (the FB part is irrelevant for closure)
    distinct=set()
    # --- seed: scan x, keep relations whose B-rough part factors into primes <= lp_bound ---
    x=1
    while len(relations)<n_seed_relations and x<4_000_000:
        Q=(x+m)**2 - N
        if Q>1:
            lp=smooth_part(Q,B)
            if lp and max(lp)<=lp_bound:
                relations.append(lp); distinct|=set(lp)
        x+=1
    print(f"  M2 seed: {len(relations)} relations, {len(distinct)} distinct large primes (B={B}, lp_bound=2^{math.log2(lp_bound):.0f})")

    # --- descent: process each distinct large prime, try to find a relation reducing it ---
    processed=set()
    level_stats=[]
    frontier=set(distinct)
    total_splits=0; total_tries=0
    for level in range(max_levels):
        new_primes=set()
        splits_this=0
        for q in list(frontier):
            if q in processed: continue
            processed.add(q)
            # special-q: solve (x+m)^2 == N (mod q) -> x == -m +- r (mod q)
            try:
                r=sqrt_mod(N % q, q)
            except Exception:
                r=None
            if r is None:
                continue
            found=False
            for sign in (r, q-r):
                x0=(sign - m) % q
                for t in range(budget_per_q):
                    x=x0 + t*q
                    if x<=0: continue
                    Q=(x+m)**2 - N
                    if Q<=1: continue
                    total_tries+=1
                    lp=smooth_part(Q,B)
                    others=[p for p in lp if p!=q]
                    # want a relation that CONTAINS q and whose other large primes are all SMALLER than q
                    if q in lp and all(p<q for p in others) and (not others or max(others)<=lp_bound):
                        relations.append(lp)
                        splits_this+=1; total_splits+=1
                        for p in others:
                            if p>B: new_primes.add(p)
                        found=True
                        break
                if found: break
        # frontier for next level = newly introduced primes not yet processed
        frontier=set(p for p in new_primes if p not in processed)
        distinct|=new_primes
        level_stats.append((level, splits_this, len(new_primes), len(relations), len(distinct)))
        print(f"    level {level}: splits={splits_this:4d}  new_distinct_primes={len(new_primes):4d}  "
              f"total_relations={len(relations):5d}  total_distinct_LP={len(distinct):5d}")
        if not frontier: break
    print(f"  M2 totals: splits={total_splits}, special-q tries={total_tries}, "
          f"avg tries/split={total_tries/max(1,total_splits):.1f}")
    print(f"  CLOSURE: relations={len(relations)} vs distinct large-prime unknowns={len(distinct)}  "
          f"(need relations > distinct to solve; gap={len(relations)-len(distinct)})")

if __name__=="__main__":
    N=make_N(24, 7)   # 48-bit
    B=200
    print(f"N={N} ({N.bit_length()}-bit)")
    M1_prime_structure(N, B=B, X=20000)
    print()
    M2_descent(N, B=B, lp_bound=1<<20, n_seed_relations=80, max_levels=8, budget_per_q=6000)
