import sys, time, math
import gmpy2
from gmpy2 import mpz
sys.set_int_max_str_digits(100000)
n = int(sys.argv[1]) if len(sys.argv) > 1 else 360
k = int(sys.argv[2]) if len(sys.argv) > 2 else 1
def isprime_small(q):
    if q < 2: return False
    for p in (2,3,5,7,11,13,17,19,23,29,31):
        if q % p == 0: return q == p
    i = 37
    while i*i <= q:
        if q % i == 0: return False
        i += 2
    return True
cov = [d+1 for d in range(1, n+1) if n % d == 0 and isprime_small(d+1)]
L = math.prod(cov); c = L*k - 1
sieve_primes = [p for p in range(3, 3_000_000, 2) if isprime_small(p) and p not in cov]
log = open(f"/tmp/prime/p855_n{n}_k{k}.log", "a")
def out(s):
    print(s); log.write(s+"\n"); log.flush()
out(f"n={n} k={k} covering={cov} L={L} c={c} sieve primes={len(sieve_primes)} start {time.strftime('%F %T')}")
t0 = time.time(); tested = 0
m = 1
while True:
    base = L*m
    hit = None
    for p in sieve_primes:
        if (pow(base % p, n, p) + c) % p == 0:
            hit = p; break
    if hit is None:
        N = mpz(base)**n + c
        tested += 1
        t1 = time.time()
        prp = gmpy2.is_strong_prp(N, 2)
        out(f"m={m} x={base} survived sieve, PRP test #{tested}: {'PRP' if prp else 'composite'} ({time.time()-t1:.1f}s, total {time.time()-t0:.0f}s)")
        if prp and gmpy2.is_prime(N, 20):
            out(f"FIRST PRIME at m={m}: x = {base} = L*{m}; f(x) = x^{n} + {c} has {len(str(N))} digits; composite for 1 <= x <= {base-1}")
            break
    elif m % 100 == 0:
        out(f"m={m} sieved (p={hit}), PRP tests so far {tested}, {time.time()-t0:.0f}s")
    m += 1
