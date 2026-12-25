# Loop 230. Complete algebraic windows in F_p[t], deg g = n in {3,4}: cosets r*H_j of the subgroup H_j of
# 2^j-th powers (size (p-1)/2^j). Count of irreducibles g + s, s in r*H_j, from THREE complete sums over curves
# (no visit of the window), checked against enumeration. Genus bookkeeping per depth j.
import sys, time, random
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/g1')
import cypari2
pari = cypari2.Pari(); pari.allocatemem(300*10**6)
from fractions import Fraction

def chi(v, p):
    v %= p
    if v == 0: return 0
    return 1 if pow(v, (p-1)//2, p) == 1 else -1

def setup(gc):
    n = len(gc); g = pari('x')**n
    for i, c in enumerate(gc): g = g + int(c)*pari('x')**(n-1-i)
    D = pari.poldisc(g + pari('s'), 'x')          # disc of g + s, polynomial in s of degree n-1
    ga = pari.subst(g, 'x', 'a')
    q = pari.divrem(g - ga, pari('x') - pari('a'), 'x')[0]
    E = pari.poldisc(q, 'x'); gp = pari.deriv(ga, 'a')
    return g, D, ga, E, gp

def polyval(P, var, v, p):
    return int(pari.lift(pari.subst(P, var, int(v)) * pari(f"Mod(1,{p})")))

def nroots(g, s, p): return len(pari.polrootsmod(g + int(s), p))

def weight(n, c, r):
    if n == 3: return Fraction((1 + c)*(3 - r), 6)
    return Fraction((2 - r)*(1 - c), 4)

def count_coset(gc, p, j, r, naive=True):
    """irreducibles g + s with s in r*H_j. Returns (count, genus of the hyperelliptic curve y^2 = D(r u^(2^j)))."""
    n = len(gc); g, D, ga, E, gp = setup(gc)
    m = 2**j; assert (p - 1) % m == 0
    # curve C1: y^2 = D(r u^m), degree (n-1) m in u  -> genus floor(((n-1)m - 1)/2) when squarefree
    Du = pari.subst(D, 's', int(r)*pari('u')**m)
    degDu = (n-1)*m; genus1 = (degDu - 1)//2
    # the three complete sums, here evaluated naively (stand-in for point counts); every term is a point of a curve
    A = 0; B = 0; C = 0
    # A = sum_{u != 0} chi(D(r u^m)) : points of C1
    Dmod = pari(f"Mod(1,{p})")*Du
    for u in range(1, p):
        A += chi(polyval(Dmod, 'u', u, p), p)
    # B = #{(a, u) : u != 0, r u^m = -g(a)} = sum_{u} r_{s(u)}  (superelliptic curve C2)
    # C = sum over the same points of chi(D(-g(a))) = chi(E(a) g'(a)^2)  (fibre product C1 x C2)
    rinv = pow(int(r), -1, p); e = (p-1)//m
    for a in range(p):
        v = (-polyval(ga, 'a', a, p)) % p
        if v == 0: continue
        t = (v*rinv) % p
        if pow(t, e, p) == 1:          # v in r*H_j: exactly m values of u
            B += m
            C += m*chi(polyval(E*gp**2, 'a', a, p), p)
    if n == 3: tot = Fraction(3*(p-1) + 3*A - B - C, 6*m)
    else:      tot = Fraction(2*(p-1) - 2*A - B + C, 4*m)
    # ramified s (D(s) = 0) inside the coset: weight formula invalid there; replace by the direct value
    for rt in pari.polrootsmod(D, p):
        s = int(pari.lift(rt))
        if s == 0: continue
        if pow((s*rinv) % p, e, p) == 1:
            c = chi(polyval(D, 's', s, p), p)
            tot -= weight(n, c, nroots(g, s, p))
            tot += 1 if int(pari.polisirreducible(pari(f"Mod(1,{p})")*(g + s))) else 0
    assert tot.denominator == 1, tot
    return int(tot), genus1

def enum_coset(gc, p, j, r):
    n = len(gc); g = setup(gc)[0]; m = 2**j; e = (p-1)//m; rinv = pow(int(r), -1, p)
    tot = 0
    for s in range(1, p):
        if pow((s*rinv) % p, e, p) == 1 and int(pari.polisirreducible(pari(f"Mod(1,{p})")*(g + s))): tot += 1
    return tot

if __name__ == "__main__":
    random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
    jmax = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    primes = [int(q) for q in pari.primes(1300) if int(q) >= 17 and int(q) <= 3000 and (int(q)-1) % 2**jmax == 0]
    fails = 0; tests = 0; t0 = time.time(); genera = {}
    for n in (3, 4):
        for _ in range(60):
            p = random.choice(primes); gc = [random.randrange(p) for _ in range(n)]
            j = random.randint(1, jmax); r = random.randrange(1, p)
            c1, gen = count_coset(gc, p, j, r); c2 = enum_coset(gc, p, j, r)
            tests += 1; genera[(n, j)] = gen
            if c1 != c2: fails += 1; print("FAIL", n, p, gc, j, r, c1, c2)
    print(f"tests {tests} fails {fails} time {time.time()-t0:.1f}s")
    print("genus of y^2 = D(r u^(2^j)) by (n, j):", sorted(genera.items()))
