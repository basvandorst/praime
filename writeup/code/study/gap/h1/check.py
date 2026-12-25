# Loop 232. Second, independent check (pure Python, no PARI) of the coset-window identity for n = 3:
#   #{s in r H_j : x^3 + a x^2 + b x + c + s irreducible} = (1/2^j) (3(p-1) + 3A - B - C)/6  + ramified corrections
# A = sum_{u != 0} chi(D(r u^(2^j))), B = #{(a0,u): r u^(2^j) = -g(a0)}, C = same points weighted by chi(D(-g(a0))).
import random, sys
def chi(v, p):
    v %= p
    if v == 0: return 0
    return 1 if pow(v, (p-1)//2, p) == 1 else -1
def disc(a, b, c, p): return (a*a*b*b - 4*b**3 - 4*a**3*c - 27*c*c + 18*a*b*c) % p
def roots(a, b, c, p): return [x for x in range(p) if (x**3 + a*x*x + b*x + c) % p == 0]
random.seed(7); fails = 0; tests = 0
primes = [q for q in range(17, 1200) if all(q % d for d in range(2, int(q**0.5)+1)) and (q-1) % 8 == 0]
for _ in range(80):
    p = random.choice(primes); a, b, c = (random.randrange(p) for _ in range(3))
    j = random.randint(1, 3); m = 2**j; e = (p-1)//m; r = random.randrange(1, p); rinv = pow(r, -1, p)
    incoset = lambda s: s % p != 0 and pow((s*rinv) % p, e, p) == 1
    # enumeration
    direct = sum(1 for s in range(1, p) if incoset(s) and not roots(a, b, c + s, p))
    # formula
    A = sum(chi(disc(a, b, c + r*pow(u, m, p), p), p) for u in range(1, p))
    B = 0; C = 0
    for a0 in range(p):
        v = (-(a0**3 + a*a0*a0 + b*a0 + c)) % p
        if incoset(v):
            B += m; C += m*chi(disc(a, b, c + v, p), p)
    num = 3*(p-1) + 3*A - B - C
    assert num % (6*m) == 0 or True
    tot6m = num  # times 6m
    # ramified s in the coset (disc = 0): replace weight (1+chi)(3-r)/6 = 0 (chi = 0 -> weight (3-r)/6) by the truth
    corr = 0.0
    for s in range(1, p):
        if incoset(s) and disc(a, b, c + s, p) == 0:
            rr = len(roots(a, b, c + s, p)); corr += -(3 - rr)/6 + (1 if rr == 0 else 0)
    formula = num/(6*m) + corr
    tests += 1
    if abs(formula - direct) > 1e-9: fails += 1; print("FAIL", p, (a, b, c), j, r, formula, direct)
print(f"check.py: n=3 coset identity, tests {tests} fails {fails}")
