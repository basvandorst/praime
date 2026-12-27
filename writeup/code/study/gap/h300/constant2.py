# O5, fast and still exact: ||Y/x^2|| = min(r, x^2-r)/x^2 with r = Y mod x^2  (pure integers)
import math
print("=== (1) the telescoping that 340 approximated ===")
exact  = sum(n**-0.5 - (n+1)**-0.5 for n in range(1, 4000000))
approx = sum(0.5*n**-1.5            for n in range(1, 4000000))
print("  sum_n [n^-1/2-(n+1)^-1/2] = %.6f  (true total x-length / sqrt Y)" % exact)
print("  sum_n (1/2)n^-3/2         = %.6f  (340's zeta(3/2)/2)" % approx)
print("  n=1: true %.4f vs approx %.4f   -> overshoot factor %.4f" % (1-2**-0.5, 0.5, approx/exact))

print("\n=== (2) exact integral (1/2) int_1^inf ||g|| g^-3/2 dg ===")
def I(a,b,c,s):
    f = lambda g: s*(2*g**0.5 + 2*c*g**-0.5)
    return f(b)-f(a)
tot = 0.0
for n in range(1, 6000000):
    tot += I(n, n+0.5, n, +1) + I(n+0.5, n+1, n+1, -1)
print("  value = %.8f   (my registered prediction: 0.25)" % (0.5*tot))

print("\n=== (3) measured sum_x ||Y/x^2|| / sqrt(Y), exact integer arithmetic ===")
for Y in (10**8, 10**10, 10**12, 3331667999977):
    A = math.isqrt(Y); num = 0; 
    s = 0.0
    for x in range(1, A+1):
        x2 = x*x; r = Y % x2
        s += min(r, x2-r)/x2
    print("  Y=%-16d  sum||gamma||/sqrt(Y) = %.6f" % (Y, s/A))
