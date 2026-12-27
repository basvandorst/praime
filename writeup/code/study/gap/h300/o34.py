import math
from fractions import Fraction as F

Y = 10**8; A = math.isqrt(Y)
f = lambda x: Y//x

print("=== O3: is the matching polynomial integer-valued at ALL integers, or only on the run? ===")
# Newton form through consecutive integers: Q(x) = sum_j D^j f(a) * C(x-a, j).
# If every D^j f(a) is an integer then Q(n) in Z for EVERY integer n (binomial basis).
def newton_coeffs(a, d):
    v = [f(a+i) for i in range(d+1)]
    for j in range(1, d+1):
        for i in range(d, j-1, -1):
            v[i] = v[i] - v[i-1]
    return v                              # v[j] = Delta^j f(a)
def Qeval(cs, a, x):
    tot = F(0)
    for j, c in enumerate(cs):
        b = F(1)
        for i in range(j):
            b *= F(x - a - i, i+1)
        tot += c*b
    return tot

# find real runs at d=2 and test Q far outside them
tested = 0; nonint = 0
for a in range(300, 3000):
    cs = newton_coeffs(a, 2)
    L = 0
    while a+L <= A and Qeval(cs, a, a+L) == f(a+L): L += 1
    if L >= 5:
        for x in (a-40, a-7, a+L+7, a+L+40, a+5000):
            if x < 1: continue
            q = Qeval(cs, a, x); tested += 1
            if q.denominator != 1: nonint += 1
        if tested > 400: break
print("  evaluated Q at %d integers well outside its run: %d non-integral" % (tested, nonint))
print("  -> integrality at the run's consecutive points FORCES integrality at every integer")
print("     (Newton/binomial basis), so 340's phrase is exact, not loose.")

print("\n=== O4: gamma an exact integer (x^2 | Y) ===")
rows = []
for x in range(2, A+1):
    if Y % (x*x) == 0:
        g = F(Y, x*x)
        # true maximal run at d=1 starting at x
        cs = newton_coeffs(x, 1); L = 0
        while x+L <= A and Qeval(cs, x, x+L) == f(x+L): L += 1
        sq = math.sqrt(2.0*x/float(g))
        rows.append((x, float(g), L, sq))
for x, g, L, sq in rows:
    bound = max(1+2**1, min(float('inf') , sq))     # 1/||gamma|| = inf, so min picks sqrt
    print("  x=%-6d gamma=%-12.1f ||gamma||=0  true run L=%-3d  sqrt(2x/gamma)=%.3f  bound=%.3f  L<=bound? %s"
          % (x, g, L, sq, bound, "yes" if L <= bound+1e-9 else "NO"))
print("  %d such x; violations: %d" % (len(rows), sum(1 for x,g,L,sq in rows if L > max(3, sq)+1e-9)))
