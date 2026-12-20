from sympy import isprime
from math import factorial as f
def ch(p,s):
    k=0
    while isprime(f(k+1)*(p+s)-s): k+=1
    return k
for p in [2506981,1656251,228698251,378903601,3240034841]:
    print(p,"first",ch(p,-1),"second",ch(p,1))
