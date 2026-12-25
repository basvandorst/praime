"""Second check (loop 279): the identity PP(p,p+h] == #{(s,a,b): s squarefree, a<b, s^2 a b in (p,p+h]} mod 2,
by direct enumeration (plain integers, no hull), against trial-division prime powers; small x."""
import random, sys
from math import isqrt
def is_pp(n):
    if n < 2: return False
    for k in range(1, 40):
        r = round(n ** (1.0 / k)); 
        for c in (r - 1, r, r + 1):
            if c >= 2 and c ** k == n:
                q = c
                if all(q % d for d in range(2, isqrt(q) + 1)): return True
    return False
def sqfree(s):
    return all(s % (d * d) for d in range(2, isqrt(s) + 1))
def lattice(p, h):
    tot = 0
    s = 1
    while s * s <= p + h:
        if sqfree(s):
            for n in range(p + 1, p + h + 1):
                if n % (s * s) == 0:
                    m = n // (s * s)
                    tot += sum(1 for a in range(1, isqrt(m) + 1) if m % a == 0 and a * a < m)
        s += 1
    return tot & 1
random.seed(int(sys.argv[1])); bad = 0; n = int(sys.argv[2])
for _ in range(n):
    p = random.randrange(10 ** 4, 10 ** 6); h = random.randrange(1, 60)
    a = lattice(p, h); b = sum(is_pp(k) for k in range(p + 1, p + h + 1)) & 1
    if a != b: bad += 1; print("MISMATCH", p, h)
print(f"windows={n} mismatches={bad}")
