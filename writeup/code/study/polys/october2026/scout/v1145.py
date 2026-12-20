import itertools, gmpy2
from gmpy2 import mpz, is_prime, powmod, invert
P=[5,7,13,17,241]
L=12
def order4(p):
    d=1
    while pow(4,d,p)!=1: d+=1
    return d
D={p:order4(p) for p in P}
best=[]
inv6={p:int(invert(6,p)) for p in P}
def sqrt_mod(x,p):
    x%=p
    for r in range(p):
        if r*r%p==x: return r
    return None
# for each prime choose residue class r mod d_p : covers m ≡ r mod d_p ; then 6a^2 ≡ -4^{-r} mod p
choices=[]
for p in P:
    opts=[]
    for r in range(D[p]):
        v=(-pow(4,(-r)%D[p],p))%p
        s=sqrt_mod(v*inv6[p],p)
        if s is not None: opts.append((r,v,s))
    choices.append(opts)
    print(p,D[p],[o[0] for o in opts])
sols=[]
for combo in itertools.product(*choices):
    cov=set()
    for p,(r,v,s) in zip(P,combo):
        cov|={m for m in range(L) if m%D[p]==r}
    if len(cov)==L: sols.append(combo)
print("covering combos with QR condition:",len(sols))
# CRT a mod M for each combo, each sign choice
M=1
for p in P: M*=p
cands=set()
for combo in sols:
    roots=[]
    for p,(r,v,s) in zip(P,combo):
        roots.append([s,(-s)%p] if s else [0])
    for rs in itertools.product(*roots):
        a=0
        for p,rr in zip(P,rs):
            Mp=M//p
            a=(a+rr*Mp*int(invert(Mp,p)))%M
        for t in range(0,6):
            aa=a+t*M
            if aa%2==1 and aa%3!=0: cands.add(aa); break
cands=sorted(cands)
print("M=",M,"candidates:",len(cands),"smallest a:",cands[:5])
import time
t0=time.time()
for a in cands[:40]:
    k=3*a*a
    # verify odd n composite by covering for n up to 400
    ok=all(any((k*2**n+1)%p==0 for p in P) for n in range(1,400,2))
    hit=None
    for n in range(2,1500,2):
        if is_prime(mpz(k)*2**n+1):
            hit=n;break
    print(a,k,"oddcovered",ok,"prime at even n=",hit)
    if hit and time.time()-t0>40: break
    if hit: break
