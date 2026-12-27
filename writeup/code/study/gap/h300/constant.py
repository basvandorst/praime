# O5: is 340's K_1/sqrt(Y) constant exactly 1/4?  Exact rationals for ||gamma||.
from fractions import Fraction as F
import math

def norm_gamma_sum(Y, A):
    """sum_{x<=A} || Y/x^2 ||  in exact rationals."""
    s = F(0)
    for x in range(1, A+1):
        g = F(Y, x*x)
        n = (2*g.numerator + g.denominator) // (2*g.denominator)   # nearest int, ties up
        d = g - n
        s += d if d >= 0 else -d
    return s

print("=== (1) the telescoping 340 approximated ===")
# 340: x-length with gamma in [n,n+1] is sqrt(Y)/(2 n^{3/2}); sum_n of that = zeta(3/2)/2
exact = sum(n**-0.5 - (n+1)**-0.5 for n in range(1, 2000000))
approx = sum(0.5*n**-1.5 for n in range(1, 2000000))
print("  sum_n [n^-1/2 - (n+1)^-1/2]      = %.6f   <- exact total x-length / sqrt(Y)" % exact)
print("  sum_n (1/2) n^-3/2  = zeta(3/2)/2 = %.6f   <- 340's value" % approx)
print("  n=1 term: exact %.4f vs approx %.4f" % (1-2**-0.5, 0.5))
print("  so 340's 1.306 overshoots the true 1.000 by %.3f" % (approx/exact))

print("\n=== (2) the exact integral (1/2) int_1^inf ||g|| g^{-3/2} dg ===")
# on [n,n+1]: ||g|| = g-n for g<=n+1/2, else n+1-g.  Antiderivatives in closed form.
def I(a, b, c, sgn):
    # int_a^b (sgn*(g - c)) g^{-3/2} dg ; int g^{-1/2}=2g^{1/2}, int g^{-3/2}=-2g^{-1/2}
    f = lambda g: sgn*(2*g**0.5 + 2*c*g**-0.5)
    return f(b) - f(a)
tot = 0.0
for n in range(1, 4000000):
    tot += I(n, n+0.5, n, +1) + I(n+0.5, n+1, n+1, -1)
print("  (1/2) * integral = %.8f    (predicted 0.25)" % (0.5*tot))

print("\n=== (3) measured, exact rationals ===")
for Y in (10**8, 10**10, 10**12):
    A = math.isqrt(Y)
    s = norm_gamma_sum(Y, A)
    print("  Y=1e%-2d  sum||gamma||/sqrt(Y) = %.6f" % (len(str(Y))-1, float(s)/A))
