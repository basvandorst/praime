import sympy as sp
from sympy import Rational as R
d,C=sp.symbols('d C')
T=(2-C+C*d)/(2*(d+2-C))
print("T(d,1) =",sp.simplify(T.subs(C,1)))
print("T at C=1/2 equals (d+3)/(2(2d+3)):",sp.simplify(T.subs(C,R(1,2))-(d+3)/(2*(2*d+3)))==0)
print("table C=1/2:",[R((2-R(1,2)+R(1,2)*k),2*(k+2-R(1,2))) for k in range(1,9)])
print("c**(d)=2(d-1)/(3d-1):",[R(2*(k-1),3*k-1) for k in range(1,9)],"limit",sp.limit(2*(d-1)/(3*d-1),d,sp.oo))
print("c*(d)=(2d-1)/(3d):",[R(2*k-1,3*k) for k in (1,2,3,4)])
# Lemma 1_d divided difference identity for f=Y/t
t=sp.symbols('t'); Y=sp.symbols('Y')
for dd in (1,2,3,4):
    nodes=sp.symbols('t0:%d'%(dd+2))
    # divided difference via recursive definition
    def ddiff(ns):
        if len(ns)==1: return Y/ns[0]
        return (ddiff(ns[1:])-ddiff(ns[:-1]))/(ns[-1]-ns[0])
    expr=sp.simplify(ddiff(list(nodes)))
    target=(-1)**(dd+1)*Y/sp.prod(nodes)
    print("d=%d divided-difference identity:"%dd, sp.simplify(expr-target)==0)
# mismatch fraction
u=sp.symbols('u')
print("int_0^1 u^(d+1) at d=2,3:",[sp.integrate(u**(k+1),(u,0,1)) for k in (2,3)])
# zeta(2)/(2 pi^2)
print("zeta(2)/(2pi^2) =",sp.simplify(sp.zeta(2)/(2*sp.pi**2)))
# C_d
for dd in (1,2,3):
    print("C_%d ="%dd, sp.N(((4*(dd+1))**(dd+1)/sp.factorial(dd+1))**sp.Rational(1,dd+1),7))
print("4e =",sp.N(4*sp.E,8))
