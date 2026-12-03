"""
RC16b: fast SIQS via RESIEVING. Instead of trial-dividing each survivor over the whole FB,
a second pass walks each prime's two root-APs and, at survivor positions, records that the
prime divides g(x). Cost ~ sum_p (2M/p) ~ 2M loglog B (like the sieve) + a few appends per
survivor, vs O(#survivors * |FB|) for trial division. Supports 1LP (RC16a). Factoring unchanged.
"""
import math, random, time
from math import isqrt, gcd
from sympy import isprime
import numpy as np
import sys
sys.path.insert(0,'.')
from siqs import legendre, tonelli, modinv, primes_upto, params, gf2_nullspace, randprime

def siqs_fast(N, use_lp=True, verbose=False, time_limit=300, lp_mult=128):
    t0=time.time()
    B,M,s_target=params(N)
    fb=[]; troot=[]; logp=[]
    for p in primes_upto(B):
        if p==2: continue
        if legendre(N,p)==1:
            fb.append(p); troot.append(tonelli(N,p)); logp.append(round(math.log2(p)))
    nfb=len(fb); need=nfb+20
    lp_bound=B*lp_mult if use_lp else 1
    target_a=max(1,isqrt(2*N)//M)
    base=math.log2(M)+0.5*math.log2(N/2)
    thr=base-(1.0*math.log2(B)+8)-(math.log2(lp_bound) if use_lp else 0.0)
    rng=random.Random(12345)
    L=2*M+1

    def pick_a():
        per=target_a**(1.0/s_target)
        pool=[i for i in range(nfb) if per/3<=fb[i]<=per*3]
        if len(pool)<s_target:
            center=min(range(nfb), key=lambda i: abs(math.log(max(fb[i],2))-math.log(per)))
            pool=list(range(max(0,center-40),min(nfb,center+40)))
        best=None
        for _ in range(30):
            cand=rng.sample(pool,min(s_target,len(pool))); prod=1
            for i in cand: prod*=fb[i]
            sc=abs(math.log(prod)-math.log(target_a))
            if best is None or sc<best[0]: best=(sc,cand)
        return best[1]

    def mask_of(fact):
        m=0
        if fact.get(-1,0)&1: m|=1
        for i in range(nfb):
            if fact.get(fb[i],0)&1: m|=(1<<(i+1))
        return m

    relations=[]; partials={}
    npolys=0; nfull=0; ncomb=0; npart=0; nsurv=0
    fb_np=np.array(fb, dtype=np.int64)
    logp_np=np.array(logp, dtype=np.float32)
    surv_idx=np.full(L, -1, dtype=np.int64)

    while len(relations)<need:
        if time.time()-t0>time_limit:
            if verbose: print(f"  TIME LIMIT {len(relations)}/{need}")
            return None,{}
        a_idx=pick_a(); a=1
        for i in a_idx: a*=fb[i]
        a_primes=[fb[i] for i in a_idx]; a_set=set(a_idx)
        Bvals=[]
        for i in a_idx:
            q=fb[i]; aq=a//q; gm=(troot[i]*modinv(aq%q,q))%q
            if gm>q//2: gm=q-gm
            Bvals.append(aq*gm)
        s=len(a_idx)
        ainv=[modinv(a%p,p) if a%p!=0 else 0 for p in fb]
        # precompute start positions (both roots) for all non-a primes, as numpy arrays
        act=[i for i in range(nfb) if i not in a_set]      # active prime indices
        for bm in range(1<<(s-1)):
            b=Bvals[0]
            for j in range(1,s):
                b += Bvals[j] if (bm>>(j-1))&1 else -Bvals[j]
            b%=a; c=(b*b-N)//a; npolys+=1
            # roots
            starts={}   # i -> (s1,s2)
            sieve=np.zeros(L, dtype=np.float32)
            for i in act:
                p=fb[i]; ai=ainv[i]; tp=troot[i]
                r1=(ai*(tp-b))%p; r2=(ai*(-tp-b))%p
                s1=(r1+M)%p; s2=(r2+M)%p
                starts[i]=(s1,s2)
                sieve[s1::p]+=logp[i]
                if s2!=s1: sieve[s2::p]+=logp[i]
            surv=np.nonzero(sieve>=thr)[0]
            if len(surv)==0:
                if len(relations)>=need: break
                continue
            nsurv+=len(surv)
            surv_idx[surv]=np.arange(len(surv))
            buckets=[[] for _ in range(len(surv))]
            # RESIEVE: walk each prime's APs, record hits on survivors
            for i in act:
                p=fb[i]; s1,s2=starts[i]
                for st in ((s1,) if s2==s1 else (s1,s2)):
                    pos=np.arange(st, L, p)
                    sid=surv_idx[pos]
                    for h in sid[sid>=0]:
                        buckets[int(h)].append(p)
            # extract relations
            for j in range(len(surv)):
                x=int(surv[j])-M
                g=a*x*x+2*b*x+c; Q=a*g
                if Q==0: continue
                val=Q; fact={}
                if val<0: fact[-1]=1; val=-val
                for p in a_primes:
                    e=0
                    while val%p==0: val//=p; e+=1
                    if e: fact[p]=fact.get(p,0)+e
                for p in buckets[j]:
                    if val%p==0:
                        e=0
                        while val%p==0: val//=p; e+=1
                        fact[p]=fact.get(p,0)+e
                Aval=(a*x+b)%N
                if val==1:
                    relations.append((mask_of(fact), Aval, fact)); nfull+=1
                elif use_lp and 1<val<=lp_bound and isprime(val):
                    npart+=1; key=val
                    if key in partials:
                        m0,A0,f0=partials[key]
                        fc=dict(f0)
                        for p,e in fact.items(): fc[p]=fc.get(p,0)+e
                        fc[key]=fc.get(key,0)+2
                        relations.append((m0^mask_of(fact), (A0*Aval)%N, fc)); ncomb+=1
                    else:
                        partials[key]=(mask_of(fact), Aval, fact)
                if len(relations)>=need: break
            surv_idx[surv]=-1       # reset for next poly
            if len(relations)>=need: break

    stats=dict(nfb=nfb,need=need,npolys=npolys,nfull=nfull,ncomb=ncomb,npart=npart,
               nsurv=nsurv,secs=time.time()-t0)
    if verbose:
        bad=0
        for mask,Aval,fact in relations:
            rhs=1
            for p,e in fact.items(): rhs=rhs*pow(p%N,e,N)%N
            if pow(Aval,2,N)!=rhs%N: bad+=1
        print(f"  [invariant] {bad}/{len(relations)} violate  (npolys={npolys} surv={nsurv} "
              f"full={nfull} comb={ncomb} part={npart}) {stats['secs']:.1f}s")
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
            if e%2: ok=False; break
            if p==-1: continue
            Y=Y*pow(p,e//2,N)%N
        if not ok: continue
        for cand in (gcd(X-Y,N), gcd(X+Y,N)):
            if 1<cand<N: return (cand,N//cand), stats
    return None, stats

if __name__=="__main__":
    from siqs import siqs as siqs_slow
    rng=random.Random(2026)
    print("== RC16b: resieving SIQS -- correctness + speed vs RC15 trial-division SIQS ==")
    print(f"  {'bits':>5} | {'slow(trialdiv)':>15} | {'fast(resieve,1LP)':>18} | {'speedup':>8}")
    for bits in (28,32,36,40,44):
        p=randprime(bits,rng); q=randprime(bits,rng); N=p*q
        t0=time.time(); r0=siqs_slow(N, time_limit=200); ts=time.time()-t0
        t0=time.time(); r1,st=siqs_fast(N, use_lp=True, time_limit=200); tf=time.time()-t0
        ok0=r0 and r0[0]*r0[1]==N; ok1=r1 and r1[0]*r1[1]==N
        sp=ts/tf if tf>0 else 0
        print(f"  {2*bits:>5} | {ts:>13.2f}s | {tf:>16.2f}s | {sp:>6.2f}x   ok_slow={ok0} ok_fast={ok1}")
