import sys, itertools, time
from sympy import factorint, isprime, n_order
t0=time.time()
pool={}
for d in range(3,90,2):
    f=factorint(2**d-1, limit=10**6)
    for q in f:
        if isprime(q) and n_order(2,q)==d: pool[q]=d
    if time.time()-t0>40: break
P=sorted(pool); print(len(P),'primes, max d',max(pool.values()),file=sys.stderr)
found=[]
for p,q in itertools.combinations(P,2):
    dp,dq=pool[p],pool[q]
    if (2*q-1)%dp or (2*p-1)%dq: continue
    n=2*p*q
    assert pow(2,n,n)==2
    found.append((n,p,q,n%3,isprime(n-1),isprime(n+1)))
for p,q,r in itertools.combinations(P[:400],3):
    n=2*p*q*r
    if (n-1)%pool[p] or (n-1)%pool[q] or (n-1)%pool[r]: continue
    found.append((n,(p,q,r),n%3,isprime(n-1),isprime(n+1)))
found.sort(key=lambda x:x[0])
for x in found: print(x)
