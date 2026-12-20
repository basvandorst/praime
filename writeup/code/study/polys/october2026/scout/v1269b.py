import math
from sympy import isprime, factorint
def two_sq(n):
    return all(e%2==0 for p,e in factorint(n).items() if p%4==3)
def three_sq(n):
    while n%4==0: n//=4
    return n%8!=7
# brute Z^3: triangle 2-q-q: vertices O, w (|w|=2), u (|u|=q, |u-w|=q)
for q in [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97]:
    n=q*q-1
    found=False
    for b in range(0,q+1):
        c2=n-b*b
        if c2<0: break
        c=math.isqrt(c2)
        if c*c==c2: found=True;break
    print(q, "Z3 brute:",found, "two_sq:",two_sq(n), "three_sq:",three_sq(n))
