from sympy import isprime, perfect_power
from math import isqrt
import bisect
for name,f in [('sqcube',lambda s:isprime(s) or isqrt(s)**2==s or round(s**(1/3))**3==s),('anypow',lambda s:isprime(s) or (s>3 and perfect_power(s) is not False))]:
    P=[s for s in range(3,80000) if f(s)]
    bad=[]
    for n in range(46,20000):
        a=P[:bisect.bisect_left(P,4*n)]
        if len(a)>=n and sum(a[-n:])>=n*(2*n+1): bad.append(n)
    print(name,bad)
