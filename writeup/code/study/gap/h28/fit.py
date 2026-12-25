from fractions import Fraction as F
from math import gcd
from sympy import symbols, interpolate, factorint, divisors, totient, isprime, factor, Rational, simplify
def saw(x):
    if x.denominator == 1: return F(0)
    return x - (x.numerator // x.denominator) - F(1,2)
def s(h,k): return sum(saw(F(r,k))*saw(F(h*r,k)) for r in range(1,k))
M={k:sum(s(h,k)**2 for h in range(1,k) if gcd(h,k)==1) for k in range(2,61)}
Ma={k:sum(s(h,k)**2 for h in range(1,k)) for k in range(2,61)}
p=symbols('p')
pts=[(q, Rational(144*q*M[q]) ) for q in [3,5,7,11,13]]
poly=interpolate(pts,p); print("prime fit 144 p M_p =", factor(poly))
for q in [17,19,23,29,31,37]:
    print(q, poly.subs(p,q) == Rational(144*q*M[q]))
# general k: test f(k)=144 k M_cop(k) against sum_{d|k} ... try: 144 k M_cop = sum_{d|k} mu(k/d)*g(d)?  Instead test multiplicativity of F(k)=144 k^2 M_all / something; print 144*k*M_all for prime powers
for k in [4,8,16,32,9,27,25]:
    print(k, Rational(144*k*M[k]), Rational(144*k*Ma[k]))
# Walum-type candidate: sum_{(h,k)=1} s^2 = (1/144) * (k^2/ k) ... try: 144 k M_cop(k) vs phi(k)*(k^2+ c)/? : print ratio 144 k^2 M_cop/(phi(k)) 
for k in range(2,31):
    print(k, Rational(144*k*k*M[k])/totient(k), Rational(144*k*k*Ma[k]))
