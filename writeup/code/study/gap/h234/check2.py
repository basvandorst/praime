import sympy as sp
# Theorem C as an algebraic identity
SA,SB,QA,QB=sp.symbols('S_A S_B Q_A Q_B')
Q=QA+QB
wA,wB=QA/Q,QB/Q
TA2,TB2,T2=SA**2/QA,SB**2/QB,(SA+SB)**2/Q
P=SA*SB/Q
print("Theorem C residual:",sp.simplify(wA*(TA2-1)+wB*(TB2-1)+2*P-(T2-1)))
# forced null: theta-average of the bracket, exactly, for small ell (B_2 Fourier-free check)
th=sp.symbols('theta')
B2=lambda x: x**2-x+sp.Rational(1,6)
for ell in (5,10):
    # bracket(theta) = 1 + 2 sum_{d<ell} (1-d/ell) 6 B2({d theta}); integrate termwise over theta in [0,1)
    tot=sp.Integer(1)
    for dd in range(1,ell):
        # int_0^1 B2({d theta}) dtheta = int_0^1 B2(u) du = 0  (d>=1)
        tot+= 2*(1-sp.Rational(dd,ell))*6*sp.integrate(B2(th),(th,0,1))
    print("ell=%d theta-average of bracket ="%ell, sp.simplify(tot))
print("int_0^1 B_2 =", sp.integrate(B2(th),(th,0,1)))
# class-number identity on small p, independent of h222
from sympy import jacobi_symbol, isprime
def hdir(p):
    chi=lambda n: jacobi_symbol(n,p)
    return sum(chi(n) for n in range(1,(p+1)//2))//(2-chi(2))
ok=0; bad=0
for p in [q for q in range(7,400) if isprime(q) and q%4==3]:
    h=hdir(p)
    for a in (1,2,3,5):
        if a%p==0: continue
        S=sum((a*t*t)//p for t in range(p))
        v=jacobi_symbol(a,p)*(S-a*(p-1)*(2*p-1)//6+(p-1)//2)
        if v==h: ok+=1
        else: bad+=1
print("class-number identity: ok=%d bad=%d"%(ok,bad))
