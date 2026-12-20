from sympy import isprime, perfect_power
from math import isqrt
def isq(s): return isqrt(s)**2==s
def iscube(s):
    r=round(s**(1/3)); return any((r+d)**3==s for d in (-1,0,1))
def anyp(s): return s>3 and perfect_power(s) is not False
kinds={'sq':lambda s:isprime(s) or isq(s),'sqcube':lambda s:isprime(s) or isq(s) or iscube(s),'anypow':lambda s:isprime(s) or anyp(s)}
def check(n,f):
    good=sorted([s for s in range(3,4*n) if f(s)],reverse=True)
    T=n*(2*n+1); st={(0,0,0)}
    for s in good:
        new=set(st)
        for (c,tot,ev) in st:
            if c==n: continue
            c2,t2=c+1,tot+s
            if t2> c2*(4*n-2*c2+1) or t2>T: continue
            new.add((c2,t2,ev+(s%2==0)))
        st=new
    return any(x[0]==n and x[1]==T and x[2]%2==0 for x in st)
import sys
k=sys.argv[1];f=kinds[k]
if 1:
    ok=[n for n in range(int(sys.argv[2]),int(sys.argv[3])) if check(n,f)]
    print(k,max(ok), [n for n in ok if n>30])
