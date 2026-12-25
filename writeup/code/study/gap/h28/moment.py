# Second moment of Dedekind sums, exact rationals, k <= 60; identify the arithmetic function.
from fractions import Fraction as F
from math import gcd
from sympy import divisors, factorint, totient
def saw(x):  # ((x)) for rational x
    if x.denominator == 1: return F(0)
    return x - (x.numerator // x.denominator) - F(1,2)
def s(h,k):
    return sum(saw(F(r,k))*saw(F(h*r,k)) for r in range(1,k))
rows=[]
for k in range(2,61):
    M_cop = sum(s(h,k)**2 for h in range(1,k) if gcd(h,k)==1)
    M_all = sum(s(h,k)**2 for h in range(1,k))
    rows.append((k,M_cop,M_all))
# candidate (Walum / Zagier): sum_{(h,k)=1} s(h,k)^2 = (1/144) * k * prod_{p|k}(1-1/p^2)*? ... test several
def J2(k): # Jordan totient
    v=k*k
    for p in factorint(k): v = v*(p*p-1)//(p*p)
    return v
print("k  144k*M_cop  phi  J2  sigma  144k*M_all  (144k*M_cop)/phi(k)")
for k,Mc,Ma in rows:
    a=144*k*Mc; b=144*k*Ma
    print(k, a, totient(k), J2(k), sum(divisors(k)), b, F(a)/totient(k) )
