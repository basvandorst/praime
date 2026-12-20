import gmpy2, time
from gmpy2 import mpz, is_prime, isqrt
t0=time.time()
small=[p for p in range(3,400) if is_prime(p)]+[487]
cands=0; hits=[]; ns=[]
for n in range(601,2001):
    g=mpz(10)**n+1
    rem=g; Sfull=mpz(1); hassq=False
    for p in small:
        e=0
        while rem%p==0: rem//=p; e+=1
        if e: Sfull*=mpz(p)**((e+1)//2)
        if e>=2: hassq=True
    if not hassq: continue
    Sfull*=rem
    rr=Sfull*Sfull//g
    assert Sfull*Sfull % g == 0
    ns.append(n)
    mmax=int(isqrt(g//rr))+1
    for m in range(1,mmax+1):
        a=rr*m*m
        if a>=g: break
        if a-1 < mpz(10)**(n-1): continue
        x=Sfull*m
        if x%2: continue
        cands+=1
        if (x-1)%3==0 or (x+1)%3==0: continue
        if is_prime(x-1) and is_prime(x+1): hits.append((n,m,x))
    if time.time()-t0>55: print("stopped at n",n); break
print("n with square factor:",ns)
print("candidates",cands,"hits",hits,"time",round(time.time()-t0,1))
