"""CHECKS4: independent re-derivation of every figure revision 4 newly asserts.
Run: python3 -I chk4.py        (exact arithmetic throughout; no floats where a claim is exact)"""
from sympy import (symbols, integrate, simplify, solve, diff, sqrt, Rational,
                   nsimplify, zeta as szeta)
from mpmath import mp, mpf, zeta, sqrt as msqrt
mp.dps = 30
u, c = symbols('u c', positive=True)
out = []

# --- F1  Corollary B: the three moments and E r(1) = -1/4, on the band c = 2 -----------
# x uniform on (X, 2X], beta = (X/x)^2 ; substitute u = x/X in (1, 2], density 1/(c-1)
Eb  = integrate(u**-2, (u, 1, 2))
Eb2 = integrate(u**-4, (u, 1, 2))
Er1 = simplify(6*Eb2 - 6*Eb + 1)
out.append(('F1 E beta', Eb, Rational(1,2)))
out.append(('F1 E beta^2', Eb2, Rational(7,24)))
out.append(('F1 E r(1)', Er1, Rational(-1,4)))

# --- F2  Proposition BC: g(c), its minimum, and g > -1/2 everywhere -------------------
g_claim = 1 - 4/c + 2/c**2 + 2/c**3
g_deriv = simplify(6*integrate(u**-4, (u, 1, c))/(c-1) - 6*integrate(u**-2, (u, 1, c))/(c-1) + 1)
out.append(('F2 closed form == derivation', simplify(g_claim - g_deriv), 0))
crit = [r for r in solve(diff(g_claim, c), c) if r.is_real and r > 1]
out.append(('F2 c*', simplify(crit[0]), simplify((1+sqrt(7))/2)))
gmin = nsimplify(g_claim.subs(c, crit[0]))
out.append(('F2 g(c*) exact', simplify(gmin - (Rational(67,27) - 28*sqrt(7)/27)), 0))
out.append(('F2 any c with g < -1/2', solve(g_claim + Rational(1,2) < 0, c), False))
out.append(('F2 g(2)', simplify(g_claim.subs(c, 2)), Rational(-1,4)))

# --- F3  the interval-count constant, two independent ways ----------------------------
closed = 4*zeta(mpf(-1)/2)*(2**(mpf(-1)/2) - 2) + 2 - 2*msqrt(2)
# (1/2) int_1^inf ||g|| g^(-3/2) dg, by EXACT antiderivatives per unit interval:
#   int (g-n) g^(-3/2) dg = 2 sqrt g + 2n/sqrt g ;  int (n+1-g) g^(-3/2) dg = -2(n+1)/sqrt g - 2 sqrt g
def term(n):
    n = mpf(n); h = n + mpf(1)/2
    F1 = lambda b: 2*msqrt(b) + 2*n/msqrt(b)
    F2 = lambda b: -2*(n+1)/msqrt(b) - 2*msqrt(b)
    return (F1(h) - F1(n)) + (F2(n+1) - F2(h))
N = 10**6
integral = (sum(term(n) for n in range(1, N+1)) + (mpf(1)/4)*2/msqrt(N+1)) / 2
out.append(('F3 closed form vs integral (12 dp)', mp.nstr(closed, 12), mp.nstr(integral, 12)))

# --- F4  the exponent-pair table: ONE rule, delta = (1 - (2p+q))/6, four published pairs
pairs = {'AAB (1/14,11/14)':        (Rational(1,14),  Rational(11,14),  Rational(1,84)),
         'Bombieri-Iwaniec (9/56,37/56)': (Rational(9,56), Rational(37,56), Rational(1,336)),
         'Huxley (32/205,269/410)': (Rational(32,205), Rational(269,410), Rational(13,2460)),
         'Bourgain (13/84,55/84)':  (Rational(13,84), Rational(55,84),  Rational(1,168))}
for name, (p, q, want) in pairs.items():
    out.append(('F4 '+name, (1 - (2*p+q))/6, want))

# --- F5  the A/B closure minimum and its delta ---------------------------------------
r = Rational(1515, 1639)
out.append(('F5 closure delta', (1-r)/6, Rational(62,4917)))

ok = True
for name, got, want in out:
    good = (str(got) == str(want)) or (got == want)
    ok &= bool(good)
    print('%-38s %-28s %-28s %s' % (name, got, want, 'OK' if good else 'FAIL'))
print('\nALL OK' if ok else '\nSOME FAILED')

# --- the run count K_1, under the two conventions, to pin the one section 340 uses ----
def K1_greedy(Y):
    A = int(Y**0.5)
    while (A+1)*(A+1) <= Y: A += 1
    while A*A > Y: A -= 1
    f = [Y//x for x in range(1, A+1)]
    runs = 0; i = 0; n = len(f)
    while i < n:
        runs += 1
        if i+1 >= n: break
        d = f[i+1]-f[i]; j = i+1
        while j+1 < n and f[j+1]-f[j] == d: j += 1
        i = j+1
    return A, runs
def K1_breaks(Y):
    A = int(Y**0.5)
    while (A+1)*(A+1) <= Y: A += 1
    while A*A > Y: A -= 1
    f = [Y//x for x in range(1, A+1)]
    d = [f[i+1]-f[i] for i in range(len(f)-1)]
    return A, 1 + sum(1 for i in range(1, len(d)) if d[i] != d[i-1])
print()
for Y in (10**8, 10**10):
    A, g1 = K1_greedy(Y); _, g2 = K1_breaks(Y)
    print('Y=%-6s greedy partition K1 = %-8d (/sqrtY %.4f)   break-count = %-8d (/sqrtY %.4f)'
          % ('1e%d'%(len(str(Y))-1), g1, g1/A, g2, g2/A))
