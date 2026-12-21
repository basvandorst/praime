"""Prime powers and the ring: p^k (k >= 2) fools the ring of r cells only if h(x) = ((x+1)^p - x^p - 1)/p vanishes mod (p, x^r - 1)."""
from ref import ring_test
from sympy import primerange
def h_zero(p,r):
    # coefficients of (x+1)^p mod (p^2, x^r - 1) by square and multiply; h = ((x+1)^p - x^p - 1)/p mod p
    M=p*p
    def mul(a,b):
        t=[0]*r
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b):
                    if y: t[(i+j)%r]=(t[(i+j)%r]+x*y)%M
        return t
    base=[0]*r; base[0]=1; base[1%r]=(base[1%r]+1)%M
    res=[0]*r; res[0]=1; e=p; b=base
    while e:
        if e&1: res=mul(res,b)
        b=mul(b,b); e>>=1
    res[p%r]=(res[p%r]-1)%M; res[0]=(res[0]-1)%M
    return all(v%M==0 for v in res)
print("check of the lemma for p < 400, r <= 9: 'p^2 fools ring r' equals 'h vanishes':",all(ring_test(p*p,r)==h_zero(p,r) for p in primerange(3,400) for r in range(1,10) if p%r or r==1))
found=[(p,r) for p in primerange(3,200000) for r in (1,) if h_zero(p,r)]
print("primes below 200000 with h(1) = 0 mod p (Wieferich):",found)
for p in (1093,3511):
    ok=[r for r in range(1,65) if p%r and h_zero(p,r)]
    print("p = %d: rings up to 64 cells for which h vanishes: %s"%(p,ok))
    for k in (2,3):
        n=p**k; fooled=[r for r in range(1,41) if ring_test(n,r)]
        print("   n = %d^%d fools the rings %s; among them rings that n does not fit (n^2 != 1 mod r): %s"%(p,k,fooled,[r for r in fooled if (n*n-1)%r]))
