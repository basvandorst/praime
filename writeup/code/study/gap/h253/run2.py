import json, math
from math import isqrt, gcd, factorial
from sympy import isprime, nextprime, prime
from unit import Machine

# P5: the criterion itself (F = factorial is established separately by P1)
bad=[n for n in range(2,20001) if (gcd(n,factorial(isqrt(n)))==1) != isprime(n)]
print("P5 failures 2..20000:",len(bad), bad[:5])

def gap(p):
    g=1
    while True:
        n=p+g
        if gcd(n,factorial(isqrt(n)))==1: return g
        g+=1

res={}
for label,start in (("above 1e4",10**4),("below 1e5",10**5-3000)):
    ps=[]; q=nextprime(start)
    while len(ps)<200: ps.append(q); q=nextprime(q)
    fails=[p for p in ps if gap(p)!=nextprime(p)-p]
    res[label]=dict(n=len(ps),failures=len(fails),lo=int(ps[0]),hi=int(ps[-1]))
    print("P6 %s: %d primes, failures %d (range %d..%d)"%(label,len(ps),len(fails),ps[0],ps[-1]))

# op count of the full construction on a real gap, unit-cost
for p in (10007, 99991):
    M=Machine(); g=M.next_gap(p)
    print("p=%d gap=%d (true %d) ops=%d maxbits=%d"%(p,g,nextprime(p)-p,M.ops,M.maxbits))
    res["ops_%d"%p]=dict(gap=g,ops=M.ops,maxbits=M.maxbits)
json.dump(res,open('gap.json','w'),indent=1)
