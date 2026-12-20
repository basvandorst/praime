import sys
from sympy import isprime
from math import isqrt
def check(n):
    good=sorted([s for s in range(3,4*n) if isprime(s) or isqrt(s)**2==s],reverse=True)
    T=n*(2*n+1)
    st={(0,0,0)}
    for s in good:
        new=set(st)
        for (c,tot,ev) in st:
            if c==n: continue
            c2,t2=c+1,tot+s
            if t2> c2*(4*n-2*c2+1): continue
            new.add((c2,t2,ev+(s%2==0)))
        st=new
    sols=[x for x in st if x[0]==n and x[1]==T and x[2]%2==0]
    return len(sols)>0
for n in range(30,51): print(n,check(n))
