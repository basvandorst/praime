from sympy import isprime, primerange, divisors, divisor_sigma, divisor_count
from fractions import Fraction as F
import time; t0=time.time()
def sext(x):
    return int(F(x**6,72)-F(5*x**5,24)-F(1493*x**4,72)+F(1027*x**3,8)+F(100471*x**2,18)-F(11971*x,6)-57347)
leg = lambda h: h*h-79*h+1601
ps = list(primerange(2, 20_000_000))
cache={}
def ok(name,Q,h):
    k=(name,h)
    if k not in cache: cache[k]=isprime(abs(Q(h)))
    return cache[k]
for name,Q in (("legendre",leg), ("sextic", lambda h: sext(h-43))):
    n=1; vals=set(); broke=False
    while n < len(ps)-1:
        g=ps[n+1]-ps[n]
        if not ok(name,Q,g//2): broke=True; break
        vals.add(abs(Q(g//2))); n+=1
    if broke: print(name, "prime for n=2..", n, "count", n-1, "distinct", len(vals), "breaks at p(n)=", ps[n], "gap", ps[n+1]-ps[n])
    else: print(name, "no break up to n=", n, "(p(n)=", ps[n], "), distinct so far", len(vals), "max half-gap seen", max(h for (nm,h) in cache if nm==name))
print("legendre values at h=90 (gap 180):", leg(90), isprime(leg(90)))
print("== 1170")
def harmonic(m): return (m*divisor_count(m)) % divisor_sigma(m) == 0
for P in (6,28,496,8128,33550336):
    print(P, harmonic(P), [d for d in divisors(P) if 1<d<P and harmonic(d)])
print("6200:", harmonic(6200), [d for d in divisors(6200) if 1<d<6200 and harmonic(d)], "perfect:", divisor_sigma(6200)==2*6200)
print("elapsed", time.time()-t0)
