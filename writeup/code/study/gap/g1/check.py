# Independent check, no PARI: (1) the n = 3 closed form written out by hand, against brute force;
# (2) the n = 4 identity 4*[irr] = (2 - r)(1 - chi(disc)) and the two complete sums, by brute force with sympy.
import random, sympy
from sympy import Poly, symbols, GF, discriminant
x = symbols('x'); random.seed(11)
def chi(v, p):
    v %= p
    return 0 if v == 0 else (1 if pow(v, (p-1)//2, p) == 1 else -1)
def closed3(P, Q, p):               # irreducibles among x^3 + P x + Q + s, s in F_p   (p > 3)
    if P % p == 0: return 2*(p-1)//3 if p % 3 == 1 else 0
    z = 1 + chi(-3*P, p)            # number of s with disc = 0
    Nsq = (p - z - chi(-3, p))//2   # sum_s chi(-4P^3 - 27(Q+s)^2) = -chi(-27)
    N12 = (p - z + chi(-3, p))//2
    N111 = (p - N12 - 2*z)//3       # roots: 3 N111 + N12 + 2 z = p
    return Nsq - N111
def brute3(P, Q, p):
    cnt = 0
    vals = [ (a*a*a + P*a + Q) % p for a in range(p)]
    hit = set((-v) % p for v in vals)          # s with a root
    return p - len(hit)                         # a cubic is irreducible iff it has no root
bad = 0; tot = 0
for p in [q for q in sympy.primerange(5, 400)]:
    for _ in range(6):
        P = random.randrange(p) if random.random() > 0.15 else 0; Q = random.randrange(p)
        tot += 1; bad += closed3(P, Q, p) != brute3(P, Q, p)
print("n=3 closed form vs brute force: %d windows, %d failures"%(tot, bad))
bad = 0; tot = 0; bad2 = 0
for p in [q for q in sympy.primerange(7, 60)]:
    for _ in range(3):
        c = [random.randrange(p) for _ in range(4)]
        total = 0; irr = 0
        for s in range(p):
            f = Poly(x**4 + c[0]*x**3 + c[1]*x**2 + c[2]*x + c[3] + s, x, modulus=p)
            d = int(discriminant(Poly(x**4 + c[0]*x**3 + c[1]*x**2 + c[2]*x + c[3] + s, x))) % p
            r = sum(1 for a in range(p) if f.eval(a) % p == 0)
            is_irr = f.is_irreducible
            irr += is_irr
            if d != 0:
                tot += 1; val = (2 - r)*(1 - chi(d, p))
                bad += (val != 4*is_irr); total += val
            else: bad2 += is_irr            # ramified s must not be irreducible
        assert total == 4*irr
print("n=4 identity 4[irr]=(2-r)(1-chi disc): %d unramified polynomials, %d failures; ramified irreducible: %d"%(tot, bad, bad2))
