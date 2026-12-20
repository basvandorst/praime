import gmpy2, sys, time
from sympy import cyclotomic_poly, divisors, primerange
from sympy.abc import x
SP=list(primerange(2,200000))
t0=time.time(); lo,hi=int(sys.argv[1]),int(sys.argv[2])
for d in range(lo,hi,2):
    for e in divisors(d):
        if e<3: continue
        c=int(cyclotomic_poly(e,x).subs(x,d))
        for p in SP:
            if p*p>c: break
            while c%p==0 and c>p: c//=p
        if c<10**45 or not gmpy2.is_prime(c): continue
        q=c; p=q-d; print("cand",d,e,len(str(q)),flush=True)
        if not gmpy2.is_prime(p): continue
        if gmpy2.prev_prime(q)!=p: continue
        assert pow(p,p,q)==p%q
        print("HIT d=%d e=%d digits=%d q=%d"%(d,e,len(str(q)),q),flush=True)
    if time.time()-t0>100: print("stopped at",d); break
