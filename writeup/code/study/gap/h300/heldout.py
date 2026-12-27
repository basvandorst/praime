import math
from fractions import Fraction as F
Y = 999999999989989          # fresh, used nowhere above
A = math.isqrt(Y)
print("HELD OUT  Y = %d   A = %d" % (Y, A))

# O5: the closed-form constant
s = 0.0
for x in range(1, A+1):
    x2 = x*x; r = Y % x2
    s += min(r, x2-r)/x2
C = 4*(-0.20788622497735456602)*(2**-0.5-2) + 2 - 2*math.sqrt(2)
print("  O5: sum||Y/x^2||/sqrt(Y) = %.6f   closed form %.6f   gap %.2e"
      % (s/A, C, abs(s/A - C)))

# O6: Proposition F1
def test(Y, x0, d, ell):
    coef = [F((-1)**i*Y, x0**(i+1)) for i in range(d+1)]
    sP=sQ=Fc=0; me=F(0)
    for t in range(ell):
        P = sum(coef[i]*F(t**i) for i in range(d+1)); Q = F(Y, x0+t)
        e = P-Q
        if abs(e)>me: me=abs(e)
        a,b = math.floor(P), math.floor(Q)
        sP+=a; sQ+=b
        if a!=b: Fc+=1
    return (sP-sQ) == (-1)**d*Fc and me<=1
bad=0; tot=0
for frac in (1.0, 0.75, 0.5):
    x0 = int(frac*A)
    for d in (1,2,3):
        ell = min(3000, max(2, int((x0**(d+2)/Y)**(1.0/(d+1)))))
        tot+=1
        if not test(Y, x0, d, ell): bad+=1; print("    FAIL x0=%d d=%d"%(x0,d))
print("  O6: F1 %d failures of %d settings" % (bad, tot))
