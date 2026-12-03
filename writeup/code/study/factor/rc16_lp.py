"""
RC16a: single large prime (1LP) on the RC15 SIQS platform.
Compares usable-relations/poly and time-to-factor WITH vs WITHOUT 1LP on matched N.
A partial relation = g(x) whose cofactor after FB trial division is one prime pL <= lp_bound.
Partials sharing a pL combine (multiply) into full relations; the extra prime cancels in parity.
"""
import math, random, time
from math import isqrt, gcd
from sympy import isprime
import numpy as np
import sys
sys.path.insert(0, '.')
from siqs import (legendre, tonelli, modinv, primes_upto, params,
                  gf2_nullspace, randprime)

def siqs_run(N, use_lp=False, verbose=False, time_limit=300, lp_mult=128):
    t0 = time.time()
    B, M, s_target = params(N)
    fb=[]; troot=[]; logp=[]
    for p in primes_upto(B):
        if p==2: continue
        if legendre(N,p)==1:
            fb.append(p); troot.append(tonelli(N,p)); logp.append(round(math.log2(p)))
    nfb=len(fb)
    need=nfb+20
    lp_bound = B*lp_mult if use_lp else 1
    sqrtN=isqrt(N); target_a=max(1, isqrt(2*N)//M)
    base=math.log2(M)+0.5*math.log2(N/2)
    margin=1.0*math.log2(B)+8
    thr = base - margin - (math.log2(lp_bound) if use_lp else 0.0)
    rng=random.Random(12345)

    def pick_a():
        per=target_a**(1.0/s_target)
        pool=[i for i in range(nfb) if per/3<=fb[i]<=per*3]
        if len(pool)<s_target:
            center=min(range(nfb), key=lambda i: abs(math.log(max(fb[i],2))-math.log(per)))
            pool=list(range(max(0,center-40),min(nfb,center+40)))
        best=None
        for _ in range(30):
            cand=rng.sample(pool,min(s_target,len(pool)))
            prod=1
            for i in cand: prod*=fb[i]
            score=abs(math.log(prod)-math.log(target_a))
            if best is None or score<best[0]: best=(score,cand)
        return best[1]

    sieve_len=2*M+1
    relations=[]            # (mask, Aval, fact)
    partials={}             # pL -> (mask, Aval, fact)
    npolys=0; nfull=0; ncomb=0; npart=0

    def factor_g(a,b,c,x,a_idx_primes):
        g=a*x*x+2*b*x+c; Q=a*g
        if Q==0: return None
        val=Q; fact={}
        if val<0: fact[-1]=1; val=-val
        for p in a_idx_primes:
            e=0
            while val%p==0: val//=p; e+=1
            if e: fact[p]=fact.get(p,0)+e
        for i in range(nfb):
            p=fb[i]
            if val%p==0:
                e=0
                while val%p==0: val//=p; e+=1
                fact[p]=fact.get(p,0)+e
            if val==1: break
        return fact, val, (a*x+b)

    def mask_of(fact):
        m=0
        if fact.get(-1,0)&1: m|=1
        for i in range(nfb):
            if fact.get(fb[i],0)&1: m|=(1<<(i+1))
        return m

    while len(relations) < need:
        if time.time()-t0 > time_limit:
            if verbose: print(f"  TIME LIMIT {len(relations)}/{need}")
            return None, {}
        a_idx=pick_a(); a=1
        for i in a_idx: a*=fb[i]
        a_primes=[fb[i] for i in a_idx]
        Bvals=[]
        for i in a_idx:
            q=fb[i]; aq=a//q
            gamma=(troot[i]*modinv(aq%q,q))%q
            if gamma>q//2: gamma=q-gamma
            Bvals.append(aq*gamma)
        s=len(a_idx)
        ainv=[modinv(a%p,p) if a%p!=0 else 0 for p in fb]
        for bm in range(1<<(s-1)):
            b=Bvals[0]
            for j in range(1,s):
                b += Bvals[j] if (bm>>(j-1))&1 else -Bvals[j]
            b%=a; c=(b*b-N)//a; npolys+=1
            sieve=np.zeros(sieve_len,dtype=np.float32)
            for i in range(nfb):
                p=fb[i]
                if a%p==0: continue
                ai=ainv[i]; tp=troot[i]
                r1=(ai*(tp-b))%p; r2=(ai*(-tp-b))%p; lp=logp[i]
                sieve[(r1+M)%p::p]+=lp
                if r2!=r1: sieve[(r2+M)%p::p]+=lp
            for ci in np.nonzero(sieve>=thr)[0]:
                x=int(ci)-M
                r=factor_g(a,b,c,x,a_primes)
                if r is None: continue
                fact,val,Aval=r
                if val==1:
                    relations.append((mask_of(fact), Aval%N, fact)); nfull+=1
                elif use_lp and val<=lp_bound and val>1 and isprime(val):
                    npart+=1
                    key=val
                    if key in partials:
                        m0,A0,f0=partials[key]
                        fc=dict(f0)
                        for p,e in fact.items(): fc[p]=fc.get(p,0)+e
                        fc[key]=fc.get(key,0)+2          # the shared large prime: Q1*Q2 = fc_smooth * pL^2
                        relations.append((m0^mask_of(fact), (A0*Aval)%N, fc)); ncomb+=1
                    else:
                        partials[key]=(mask_of(fact), Aval%N, fact)
                if len(relations)>=need: break
            if len(relations)>=need: break

    stats=dict(nfb=nfb, need=need, npolys=npolys, nfull=nfull, ncomb=ncomb,
               npart=npart, secs=time.time()-t0, lp_bound=lp_bound)
    # INVARIANT CHECK: every relation must satisfy Aval^2 == prod(fact) (mod N)
    if verbose:
        bad=0
        for mask,Aval,fact in relations:
            rhs=1
            for p,e in fact.items():
                rhs = rhs * pow(p % N, e, N) % N   # p may be -1
            if pow(Aval,2,N) != rhs % N:
                bad+=1
        print(f"  [invariant] {bad}/{len(relations)} relations VIOLATE Aval^2==prod(fact) mod N")
    # linear algebra
    deps=gf2_nullspace([r[0] for r in relations])
    for subset in deps:
        idxs=[i for i in range(len(relations)) if (subset>>i)&1]
        if not idxs: continue
        X=1; total={}
        for i in idxs:
            _,Aval,fact=relations[i]; X=X*Aval%N
            for p,e in fact.items(): total[p]=total.get(p,0)+e
        Y=1; ok=True
        for p,e in total.items():
            if e%2!=0: ok=False; break
            if p==-1: continue
            Y=Y*pow(p,e//2,N)%N
        if not ok: continue
        for cand in (gcd(X-Y,N), gcd(X+Y,N)):
            if 1<cand<N:
                return (cand, N//cand), stats
    return None, stats

if __name__=="__main__":
    rng=random.Random(2026)
    print("== RC16a: 1LP vs no-LP, matched N ==")
    print(f"  {'bits':>5} {'|FB|':>5} | {'NOLP: poly':>10} {'rel/poly':>9} {'secs':>7} | "
          f"{'1LP: poly':>10} {'full':>6} {'comb':>6} {'part':>7} {'rel/poly':>9} {'secs':>7} | {'speedup':>8}")
    for bits in (26,30,34):
        p=randprime(bits,rng); q=randprime(bits,rng); N=p*q
        r0,s0=siqs_run(N, use_lp=False, time_limit=150)
        r1,s1=siqs_run(N, use_lp=True,  time_limit=150)
        ok0 = r0 and r0[0]*r0[1]==N; ok1 = r1 and r1[0]*r1[1]==N
        rp0=s0['need']/s0['npolys']; rp1=s1['need']/s1['npolys']
        sp = s0['secs']/s1['secs'] if s1['secs']>0 else 0
        print(f"  {2*bits:>5} {s0['nfb']:>5} | {s0['npolys']:>10} {rp0:>9.2f} {s0['secs']:>7.2f} | "
              f"{s1['npolys']:>10} {s1['nfull']:>6} {s1['ncomb']:>6} {s1['npart']:>7} {rp1:>9.2f} {s1['secs']:>7.2f} | "
              f"{sp:>7.2f}x  ok={ok0 and ok1}")
