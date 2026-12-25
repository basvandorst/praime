"""independent checks: band_count vs direct sum; D_half vs plain integers; window_parity vs sympy prime powers"""
import sys, math, random
sys.path.insert(0, __import__('os').path.dirname(__file__))
import gaprun, sympy
random.seed(1)
bad = 0
for Y in [10**4+7, 99991, 10**6+3, 123456789, 10**8+7] + [random.randrange(10**5, 10**7) for _ in range(40)]:
    A = math.isqrt(Y); c, z = gaprun.band_count(Y)
    d = sum(Y // x for x in range(z + 1, A + 1))
    bad += (c != d)
print("band_count mismatches:", bad)
bad = 0
for N in [random.randrange(1, 10**6) for _ in range(30)] + list(range(1, 200)):
    s = math.isqrt(N); D = sum(1 for a in range(1, N + 1) for b in range(1, N // a + 1)) if N < 300 else 2 * sum(N // x for x in range(1, s + 1)) - s * s
    bad += (gaprun.D_half(N) != (D - s) // 2)
print("D_half mismatches:", bad)
bad = 0
for _ in range(300):
    p = random.randrange(10**5, 10**7); h = random.randrange(1, 60)
    pp = sum(1 for n in range(p + 1, p + h + 1) if sympy.perfect_power(n) and sympy.isprime(sympy.perfect_power(n)[0]) or sympy.isprime(n))
    bad += (gaprun.window_parity(p, h) != pp % 2)
print("window_parity mismatches (300 windows):", bad)
