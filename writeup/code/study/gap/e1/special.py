# Special centres over F_2: irreducibles t^n + g, deg g < k (class c = 0, m = n - k), vs a generic centre.
import sys, random
def pmod(a, b):
    db = b.bit_length()
    while a.bit_length() >= db: a ^= b << (a.bit_length() - db)
    return a
def pmulmod(a, b, f):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a.bit_length() == f.bit_length(): a ^= f
    return r
def pgcd(a, b):
    while b: a, b = b, pmod(a, b)
    return a
def irreducible(f):       # Ben-Or
    n = f.bit_length() - 1; x = 2; y = x
    for i in range(1, n//2 + 1):
        y = pmulmod(y, y, f)
        if pgcd(f, y ^ x) != 1: return False
    return True
random.seed(1)
print("n k m | N(centre t^n) | generic centres: mean, min, max over 20 | expected 2^k/n")
for n in (8, 12, 16, 20, 24, 32, 40):
    for k in (n//4, n//2 - 1, n//2, n//2 + 2):
        if k < 2 or k > 16: continue
        sp = sum(irreducible((1 << n) | g) for g in range(1 << k))
        gen = []
        for _ in range(20):
            c = (1 << n) | (random.getrandbits(n - k) << k)
            gen.append(sum(irreducible(c | g) for g in range(1 << k)))
        print(n, k, n-k, "|", sp, "|", "%.1f" % (sum(gen)/20), min(gen), max(gen), "| %.1f" % (2**k/n))
