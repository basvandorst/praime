# Second moment of Dedekind sums at larger k by reciprocity (exact Fractions), vs Zhang's main term
from fractions import Fraction as F
from math import gcd
from sympy import factorint, totient
def s(h,k):
    # exact Dedekind sum via reciprocity: s(h,k)+s(k,h) = -1/4 + (h/k + k/h + 1/(hk))/12
    h%=k
    if k==1 or h==0: return F(0)
    sign=F(1); tot=F(0)
    a,b=h,k   # compute s(a,b)
    while a>1:
        tot += sign*(F(-1,4) + (F(a,b)+F(b,a)+F(1,a*b))/12)
        sign=-sign
        a,b=b%a,a
    # s(1,b) = (b-1)(b-2)/(12b)
    tot += sign*F((b-1)*(b-2),12*b) if a==1 else 0
    return tot
def moment(k):
    return sum(s(h,k)**2 for h in range(1,k) if gcd(h,k)==1)
def zhang(k):
    f=factorint(k); v=F(5,144)*k*int(totient(k))
    for p,a in f.items():
        v*= ( (1+F(1,p))**2 - F(1,p**(3*a+1)) ) / (1+F(1,p))
    return v
# sanity: exact small k vs direct
import itertools
for k in [1009, 1013, 1021, 1024, 1023, 1025, 31*33, 1000, 2003, 2021, 2047, 2048]:
    m=moment(k); z=zhang(k)
    print(k, dict(factorint(k)), float(m), float(z), "ratio", round(float(m/z),4), "diff/k^1.5", round(float((m-z))/k**1.5,4))
