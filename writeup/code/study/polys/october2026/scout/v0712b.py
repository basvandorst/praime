from sympy import isprime
from math import isqrt
P=[s for s in range(3,40000) if isprime(s) or isqrt(s)**2==s]
import bisect
res=[]
for n in range(34,10000):
    a=P[:bisect.bisect_left(P,4*n)]
    odd=[s for s in a if s%2]; ev=[s for s in a if s%2==0]
    best=-1
    for t in range(0,len(ev)//2+1):
        k=2*t
        if n-k>len(odd) or n-k<0: continue
        m=(sum(ev[-k:]) if k else 0)+(sum(odd[-(n-k):]) if n-k else 0)
        best=max(best,m)
    if best>=n*(2*n+1): res.append((n,best-n*(2*n+1)))
print(res)
