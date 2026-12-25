# independent check: direct prime sum (no zeros) with the same Gaussian kernel says what width w decides every candidate;
# then T = kappa*x/w. Plain integers + sympy. Also one zero-sum evaluation with mpmath zeros for x near 1000.
import math, sympy, mpmath
def all_ok(p, w):
    q = sympy.nextprime(p)
    for n in range(p+2, q+3, 2):
        B = sum(math.exp(-0.5*((r-n)/w)**2) for r in sympy.primerange(q, n+int(8*w)+3))  # primes > p only (those <= p are subtracted)
        if abs(B - (1.0 if sympy.isprime(n) else 0.0)) >= 0.5: return False
    return True
for x0 in (1000, 10000, 40000):
    p = sympy.nextprime(x0); ws = []
    for _ in range(50):
        w = 20.0
        while not all_ok(p, w): w /= 1.02
        ws.append(w); p = sympy.nextprime(p)
    ws.sort(); wm = ws[25]
    print("x0=%d median max width w (ALL) = %.2f  -> T/x = 2.5/w = %.2f" % (x0, wm, 2.5/wm))
# zero-sum with mpmath zeros (independent of the Odlyzko file), x = 1013, T ~ 300: value of the smoothed density
mpmath.mp.dps = 20; s = 2.5/300; L = math.log(1013.0)
zs = []; k = 1
while True:
    z = float(mpmath.zetazero(k).imag)
    if z > 300: break
    zs.append(z); k += 1
A = 2*math.cosh(L/2)*math.exp(s*s/8) - 2*sum(math.cos(z*L)*math.exp(-0.5*(s*z)**2) for z in zs) - 1013**-0.5
D = sum(math.log(list(sympy.factorint(n))[0])/math.sqrt(n)*math.exp(-0.5*((math.log(n)-L)/s)**2)/(s*math.sqrt(2*math.pi)) for n in range(900, 1130) if len(sympy.factorint(n)) == 1)
print("zeros(mpmath, %d zeros, T=300) %.4f  direct prime-power sum %.4f" % (len(zs), A, D))
