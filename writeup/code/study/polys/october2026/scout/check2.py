from sympy import isprime, primerange, divisors, divisor_sigma, divisor_count
from fractions import Fraction as F
from collections import Counter
import time; t0=time.time()
print("== 1190 corrected")
val = ((9*9+9)//9)**(9+9//9) - 6*7 + 9
print("((9*9+9)/9)^(9+9/9) - 6*7 + 9 =", val, val==9999999967, "digits match:", Counter("9999999967")==Counter("9999"+"999"+"6"+"7"+"9"))
print("== 1217 variants")
def sext(x):
    v = F(x**6,72)-F(5*x**5,24)-F(1493*x**4,72)+F(1027*x**3,8)+F(100471*x**2,18)-F(11971*x,6)-57347
    return int(v)
print("sextic sign on x=-42..15: min", min(sext(x) for x in range(-42,16)), "all positive:", all(sext(x)>0 for x in range(-42,16)))
leg = lambda h: h*h-79*h+1601
print("legendre h^2-79h+1601 prime h=0..79:", all(isprime(leg(h)) for h in range(80)), "h=80:", isprime(leg(80)))
ps = list(primerange(2, 20_000_000))
cache={}
def ok(Q,h):
    k=(Q.__name__,h)
    if k not in cache: cache[k]=isprime(abs(Q(h)))
    return cache[k]
for Q in (leg, lambda h: sext(h-43)):
    Q.__name__ = getattr(Q,'__name__','lam')
    n=1; vals=set()
    while n < len(ps)-1:
        g=ps[n+1]-ps[n]
        if not ok(Q,g//2): break
        vals.add(abs(Q(g//2))); n+=1
    print(Q.__name__, "prime for n=2..", n, "count", n-1, "distinct", len(vals), "breaks at p(n)=", ps[n], "gap", ps[n+1]-ps[n])
print("== 1170: even perfect numbers, nontrivial divisors harmonic?")
def harmonic(m): return (m*divisor_count(m)) % divisor_sigma(m) == 0
for P in (6,28,496,8128,33550336):
    print(P, harmonic(P), [d for d in divisors(P) if 1<d<P and harmonic(d)])
print("6200:", harmonic(6200), [d for d in divisors(6200) if 1<d<6200 and harmonic(d)], "perfect:", divisor_sigma(6200)==2*6200)
print("elapsed", time.time()-t0)
