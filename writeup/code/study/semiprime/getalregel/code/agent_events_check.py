# Onafhankelijke controle van drie 'deelbaarheids-achtige' eerste-gebeurtenis-regels op grote semipriemen (stdlib).
import random
from math import isqrt, comb, gcd
def primes(N):
    s=bytearray([1])*(N+1); s[0]=s[1]=0
    for i in range(2,isqrt(N)+1):
        if s[i]: s[i*i::i]=bytearray(len(s[i*i::i]))
    return [i for i in range(N+1) if s[i]]
def lucas_binom_mod_p(n,k,p):   # C(n,k) mod p via Lucas
    r=1
    while n or k:
        a,b=n%p,k%p
        if b>a: return 0
        r=r*comb(a,b)%p; n//=p; k//=p
    return r
def crt(a,p,b,q): return (a+p*((b-a)*pow(p,-1,q)%q))%(p*q)
def ceilsqrt(n): r=isqrt(n); return r+(r*r<n)
rnd=random.Random(5); P=[x for x in primes(100000) if x>2]
ok1=ok1b=ok2=ok3=0; T=40
for _ in range(T):
    p,q=sorted(rnd.sample(P,2)); n=p*q
    # 1. C(n,q) mod n == p  (en voor k<q, gcd(k,n)=1: C(n,k) ≡ 0; k=jp<q: waarde = q·t ≥ q > k dus geen eerdere index)
    v=crt(lucas_binom_mod_p(n,q,p),p,lucas_binom_mod_p(n,q,q),q)
    ok1 += (v==p)
    # eerste k met C(n,k) mod n ∈ [1,k): controle met Lucas voor k ≤ q (alleen veelvouden van p kunnen vuren)
    first=None
    for k in range(1,q+1):
        if k%p and k%q: continue
        v=crt(lucas_binom_mod_p(n,k,p),p,lucas_binom_mod_p(n,k,q),q)
        if 1<=v<k: first=(k,v); break
    ok1b += (first==(q,p))
    # 2. eerste k≥1 met ⌊n/k⌋ == n mod k  → q−1
    k=1
    while n//k != n%k: k+=1
    ok2 += (k==q-1)
    # 3. eerste k≥⌈√n⌉ met k | (k² mod n) → q
    k=ceilsqrt(n)
    while (k*k%n)%k: k+=1
    ok3 += (k==q)
print(f"{T} willekeurige semipriemen p<q<10^5:")
print(f"  C(n,q) mod n = p: {ok1}/{T};  eerste k met C(n,k) mod n gelijk aan eerdere index = q (met waarde p): {ok1b}/{T}")
print(f"  eerste k met ⌊n/k⌋ = n mod k  is q−1: {ok2}/{T}")
print(f"  eerste k ≥ ⌈√n⌉ met k | (k² mod n)  is q: {ok3}/{T}")
