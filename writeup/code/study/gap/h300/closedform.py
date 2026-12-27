import math
# term_n of (1/2)*int_1^inf ||g|| g^{-3/2} dg, computed in closed form by hand:
#   (1/2)[ 8 sqrt(n+1/2) - 4 sqrt(n) - 4 sqrt(n+1) ]  =  4sqrt(n+1/2) - 2sqrt(n) - 2sqrt(n+1)
# asymptotically +(1/8) n^{-3/2}, so the tail from N is ~ (1/4) N^{-1/2}.
def partial(N):
    s = 0.0
    for n in range(1, N+1):
        s += 4*math.sqrt(n+0.5) - 2*math.sqrt(n) - 2*math.sqrt(n+1)
    return s
for N in (10**5, 10**6, 10**7):
    p = partial(N); tail = 0.25/math.sqrt(N)
    print("  N=%-9d partial=%.9f  + asymptotic tail %.9f  = %.9f" % (N, p, tail, p+tail))

z = -0.20788622497735456602   # zeta(-1/2)
C = 4*z*(2**-0.5 - 2) + 2 - 2*math.sqrt(2)
print("\n  closed form  4*zeta(-1/2)*(1/sqrt2 - 2) + 2 - 2*sqrt2 = %.9f" % C)
print("  (derivation: zeta(s,1/2)=(2^s-1)zeta(s) at s=-1/2, zeta(-1/2,3/2)=zeta(-1/2,1/2)-1/sqrt2)")
