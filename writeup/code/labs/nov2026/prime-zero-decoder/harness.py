import numpy as np, math, gmpy2
B=100
def sieve(n):
    s=np.ones(n+1,dtype=bool); s[:2]=False
    for i in range(2,int(n**.5)+1):
        if s[i]: s[i*i::i]=False
    return s
SV=sieve(3_000_000); PR=np.nonzero(SV)[0]
SMALL=[int(q) for q in PR[PR<=B]]
PRIMORIAL=1
for q in SMALL: PRIMORIAL*=q
MERT=1.0
for q in SMALL: MERT*=1-1/q
M30=30/8
def isprime(y): return gmpy2.is_prime(int(y),25)
def score(name,pairs,verbose=True):
    """pairs: iterable of (p,y). Distinct y only, y>p required. Returns dict."""
    seen=set(); n=0; hit=0; e30=0.0; nr=0; hitr=0; edeep=0.0
    for p,y in pairs:
        if y is None: continue
        y=int(y)
        if y<=p or y in seen: continue
        seen.add(y); n+=1
        pr=isprime(y); hit+=pr
        ly=math.log(y)
        if math.gcd(y,30)==1: e30+=M30/ly
        if math.gcd(y,PRIMORIAL)==1:
            nr+=1; hitr+=pr; edeep+=1/(ly*MERT)
    z30=(hit-e30)/math.sqrt(max(e30*(1-e30/max(n,1)),1e-9)) if n else 0
    zd=(hitr-edeep)/math.sqrt(max(edeep*(1-edeep/max(nr,1)),1e-9)) if nr else 0
    r=dict(name=name,n=n,hit=hit,e30=e30,z30=z30,rough=nr,hitr=hitr,edeep=edeep,zdeep=zd,
           bits30=math.log2(hit/e30) if hit and e30 else float('nan'),bitsdeep=math.log2(hitr/edeep) if hitr and edeep else float('nan'))
    if verbose: print(f"{name:44s} n={n:6d} hits={hit:6d} exp30={e30:8.1f} z30={z30:6.1f} bits30={r['bits30']:+.3f} | rough={nr:6d} hits={hitr:6d} expdeep={edeep:8.1f} zdeep={zd:6.1f} bitsdeep={r['bitsdeep']:+.3f}")
    return r
def primes_in(a,b): return PR[(PR>=a)&(PR<=b)]
TRAIN=(1_000_000,1_200_000); HOLD=(2_500_000,2_700_000)
def run(name,f):
    out=[]
    for tag,(a,b) in (("train",TRAIN),("hold",HOLD)):
        ps=primes_in(a,b)
        out.append(score(f"{name} [{tag}]",((int(p),f(int(p),i,ps)) for i,p in enumerate(ps))))
    return out
