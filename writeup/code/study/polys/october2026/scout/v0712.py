from sympy import isprime
from math import isqrt
def avail(n):
    return [s for s in range(3,4*n) if isprime(s) or isqrt(s)**2==s]
for n in range(25,80):
    a=avail(n); ok = len(a)>=n and sum(sorted(a)[-n:])>=n*(2*n+1)
    # refined: odd values only plus even squares, number of even sums even
    odd=[s for s in a if s%2]; ev=[s for s in a if s%2==0]
    best=-1
    for t in range(0,len(ev)//2+1):
        k=2*t
        if n-k>len(odd) or n-k<0: continue
        m=sum(sorted(ev)[-k:]) if k else 0
        m+=sum(sorted(odd)[-(n-k):]) if n-k else 0
        best=max(best,m)
    print(n,len(a),ok, best>=n*(2*n+1), best-n*(2*n+1))
