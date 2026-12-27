from fractions import Fraction as F
from sympy import symbols, simplify, sqrt, Rational, log, nsimplify, Integer
import math

print("== 1. Li's curvature law vs our output-size table ==")
R=symbols('R', positive=True)
li=(R+3)/(4*R+6); ours=(R+3)/(2*(2*R+3))
print("  symbolic difference:", simplify(li-ours), " (0 means same rational function)")
print("  row:", [str(F(d+3,2*(2*d+3))) for d in range(1,10)])
print("  limit d->oo:", simplify((R+3)/(2*(2*R+3)).subs(R,10**9)), "~ 1/4")

print("== 2. Li's 9/28 inside our degree-4 window ==")
print("  7/22 =",F(7,22),"=",float(F(7,22)),"  9/28 =",float(F(9,28)),"  1/3 =",float(F(1,3)))
print("  7/22 < 9/28 < 1/3 :", F(7,22)<F(9,28)<F(1,3))

print("== 3. table exponent triangular: h = T_R/(3T_R+1) ==")
for r in range(2,9):
    T=r*(r+1)//2; print("   R=%d  T_R=%2d  h=%s=%.6f" % (r,T,F(T,3*T+1),float(F(T,3*T+1))))
print("  R=4 is unique integer optimum: curvature (R+3)/(4R+6) vs table T/(3T+1)")
for r in (3,4,5):
    T=r*(r+1)//2
    print("   R=%d: curvature %s=%.6f   table %s=%.6f   max=%.6f"%(r,F(r+3,4*r+6),float(F(r+3,4*r+6)),F(T,3*T+1),float(F(T,3*T+1)),max(float(F(r+3,4*r+6)),float(F(T,3*T+1)))))

print("== 4. ND3 balance and Theorem SS fixed point ==")
Y=symbols('Y', positive=True)
M=symbols('M', positive=True)
A=sqrt(Y)
# min_M [M + 2A/M]
Mstar=simplify(sqrt(2*A)); cost=simplify(Mstar+2*A/Mstar)
print("  M* =",Mstar,"=",simplify(Mstar/(Y**Rational(1,4))),"* Y^(1/4)")
print("  min cost =",cost,"=",simplify(cost/(Y**Rational(1,4))),"* Y^(1/4)")
print("  H* = A/M* =",simplify(A/Mstar),"=",simplify(A/Mstar/(Y**Rational(1,4))),"* Y^(1/4)  (1/sqrt2 = %.6f)"%(1/math.sqrt(2)))
print("  M*.H* = ", simplify(Mstar*(A/Mstar)), " (should be sqrt(Y))")

print("== 5. the taper constant 1+ln(M/2) ==")
# E|ND| = 2A/M ; E|Shell(H)| = 2H + 2H ln(A/2H) ; H=A/M
H=A/M
shell=2*H+2*H*log(A/(2*H)); nd=2*A/M
print("  ratio simplified:", simplify(shell/nd))
for m in (32,100,1000):
    print("   M=%4d: 1+ln(M/2) = %.6f" % (m, 1+math.log(m/2)))

print("== 6. Theorem S constant ==")
print("  pi/ln2 =", math.pi/math.log(2))
print("== 7. quantum: composition and exactness crossing ==")
print("  2+sqrt2 =", 2+math.sqrt(2), "   0.525/2 =", 0.525/2)
c2=64*math.pi**2
L=(c2+math.sqrt(c2**2-4*c2))/2
print("  M_exact=N at L =", L, " log10 p =", L/math.log(10))
print("== 8. zeta(2)/(2 pi^2) ==", float(nsimplify('pi**2/6')/(2*math.pi**2)))
