from sympy import *
from fractions import Fraction as F
out=[]
d,C,R,t,x0,Y,l,M,n=symbols('d C R t x0 Y l M n', positive=True)

# 1. BR threshold 2 sqrt(l): |E| <= |S|/M, |S| = 2l/M  =>  2l/M^2 <= 1/2
sol=solve(Eq(2*l/M**2, Rational(1,2)), M); out.append(("BR threshold from the bound", [simplify(s) for s in sol]))
out.append(("bound at M=4 sqrt(l)", simplify((2*l/M**2).subs(M,4*sqrt(l)))))

# 2. BR2 Taylor-error closed form, degrees 1..6
Q=Y/(x0+t)
rows=[]
for dd in range(1,7):
    P=sum(Q.diff(t,k).subs(t,0)*t**k/factorial(k) for k in range(dd+1))
    claim=(-1)**dd*Y*t**(dd+1)/(x0**(dd+1)*(x0+t))
    rows.append((dd, simplify(P-Q-claim)==0))
out.append(("P_d - Q = (-1)^d Y t^(d+1)/(x0^(d+1)(x0+t)), d=1..6", rows))

# 3. taper constant
H=sqrt(Y)/M; A=sqrt(Y)
out.append(("taper (2H+2H ln(A/2H))/(2A/M)", simplify((2*H+2*H*log(A/(2*H)))/(2*A/M))))

# 4. section 327's exponent vs T(d,C)
T=(2-C+C*d)/(2*(d+2-C))
mine=Rational(1,2)+d*(C-1)/(2*(d+1+C))
out.append(("T(d,1/2) - (d+3)/(2(2d+3))", simplify(T.subs(C,Rational(1,2))-(d+3)/(2*(2*d+3)))))
out.append(("mine - T at C=1/2", simplify((mine-T).subs(C,Rational(1,2)))))
out.append(("mine - T at C=1", simplify((mine-T).subs(C,1))))
out.append(("mine - T, general", simplify(mine-T)))
out.append(("327's stated discrepancy matches", simplify(mine-T+d*(2*C-1)*(C-1)/(2*(d**2+3*d+2+C-C**2)))==0))
out.append(("T(d,1)", simplify(T.subs(C,1))))

# 5. row, c**, caps
out.append(("row (d+3)/(2(2d+3)) d=1..9", [str(F(k+3,2*(2*k+3))) for k in range(1,10)]))
out.append(("c** = 2(d-1)/(3d-1) d=1..8", [str(F(2*(k-1),3*k-1)) for k in range(1,9)]))
caps=[(r, max(F(r+3,4*r+6), F(r*(r+1)//2,3*(r*(r+1)//2)+1))) for r in range(2,9)]
out.append(("max(curvature, table) R=2..8", [(r,str(v),float(v)) for r,v in caps]))
out.append(("7/22 < 9/28 < 1/3", (float(F(7,22)), float(F(9,28)), float(F(1,3)), F(7,22)<F(9,28)<F(1,3))))

# 6. Hypothesis K: delta from S1 ~ Y^(1/3), S2 ~ Y^(1/4)
out.append(("S1/S2 exponent", F(1,3)-F(1,4)))
out.append(("zeta(1+delta)/pi at delta=0.09", N(zeta(1+Rational(9,100))/pi,6)))
# vdC second-derivative test with lambda ~ Y^(1/6), K0 ~ Y^(1/6)
lam=Y**Rational(1,6); K0=Y**Rational(1,6)
out.append(("K0*sqrt(lambda) + 1/sqrt(lambda)", simplify(K0*sqrt(lam)), simplify(1/sqrt(lam))))
out.append(("mismatch fraction 1/(d+2) at d=2,3", (F(1,4), F(1,5))))
for o in out: print(o)
