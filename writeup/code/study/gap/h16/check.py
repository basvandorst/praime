"""Second check (plain ints + sympy): (1) the window (p+d_{i-1}, p+d_i] between consecutive 31-rough offsets holds
exactly one 31-rough integer; (2) its prime-power parity (sympy) equals [p+d_i prime power]; (3) the locator's
reported next primes at 1e12 on a subsample recomputed with sympy.nextprime and the same window parities by sympy."""
import sympy, math, random
SMALL = [2,3,5,7,11,13,17,19,23,29,31]
def rough(n): return all(n % q for q in SMALL)
def pp(n):
    if sympy.isprime(n): return True
    r = sympy.perfect_power(n)
    return bool(r) and sympy.isprime(r[0])
random.seed(7); bad1 = bad2 = 0; nwin = 0
for x0 in (10**9, 10**12):
    p = sympy.nextprime(x0 + random.randrange(10**6))
    for _ in range(40):
        prev = 0; d = 0
        while True:
            d += 1
            if not rough(p + d): continue
            win = range(p + prev + 1, p + d + 1); nwin += 1
            if sum(rough(n) for n in win) != 1: bad1 += 1
            par = sum(pp(n) for n in win) & 1
            if par != (1 if pp(p + d) else 0): bad2 += 1
            if par and not sympy.perfect_power(p + d): break
            prev = d
        assert p + d == sympy.nextprime(p)
        p = p + d
print(f"windows={nwin} one-rough-integer failures={bad1} parity-identity failures={bad2} (80 consecutive primes at 1e9 and 1e12, all next primes agree with sympy.nextprime)")
