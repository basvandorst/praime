import math, random
from sympy import symbols, simplify, summation, Sum, expand, together, cancel, Rational, factor
Y, x0, t, ell = symbols('Y x0 t ell', positive=True)
# P9: closed form of sum_t delta(t), delta = Y t^3/(x0^3 (x0+t))
# polynomial division: t^3/(x0+t) = t^2 - x0 t + x0^2 - x0^3/(x0+t)
lhs = Y*t**3/(x0**3*(x0+t))
rhs = (Y/x0**3)*(t**2 - x0*t + x0**2) - Y/(x0+t)
print("P9 termwise difference:", simplify(lhs - rhs))
# Prop BR2 shape: P_2 - Q
Q = Y/(x0+t); P2 = Y*(x0**2 - x0*t + t**2)/x0**3
print("P_2 - Q  - (Y t^3/(x0^3(x0+t))) =", simplify(P2 - Q - Y*t**3/(x0**3*(x0+t))))
# unregistered structural identity: E = sum{Q} - sum{P_2}
rnd = random.Random(613229)
bad = 0; n = 0
for _ in range(4):
    Yv = rnd.randrange(10**8, 10**10); xv = math.isqrt(Yv)
    lo,hi=1,1
    while Yv*hi**3 <= xv**3*(xv+hi): hi*=2
    while lo<hi:
        m=(lo+hi+1)//2
        if Yv*m**3 <= xv**3*(xv+m): lo=m
        else: hi=m-1
    L=lo; D=xv**3
    from fractions import Fraction as Fr
    nF=0; fq=Fr(0); fp=Fr(0); sd=Fr(0)
    for tt in range(L):
        N=Yv*(xv*xv-xv*tt+tt*tt); q,r=divmod(N,D)
        fQv=Fr(Yv,xv+tt); fQ=Yv//(xv+tt)
        if q-fQ==1: nF+=1
        fq += fQv-fQ; fp += Fr(r,D); sd += Fr(Yv*tt**3, D*(xv+tt))
    n+=1
    E = Fr(nF) - sd
    if E != fq - fp: bad+=1; print("  MISMATCH at Y=%d"%Yv)
print("E = sum{Q} - sum{P_2} (exact rationals): %d failures of %d pieces" % (bad, n))
