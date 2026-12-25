"""Next-prime locator on WINDOW parities (loop 289).
Oracle: window_pp_parity(p, h) = #{prime powers in (p, p+h]} mod 2, by lattice counts (winpar.py).
Wheel: candidates are the z-rough offsets d (gcd(p+d, z#) = 1), z = 31.
Variant b (incremental): for consecutive rough offsets d_{i-1} < d_i query the window (p+d_{i-1}, p+d_i].
  Its only z-rough integer is p+d_i; non-rough integers are composite unless they are powers of primes <= z
  (precomputed set SMALLPP, removed exactly).  So parity = [p+d_i is a prime power].  If p+d_i is a perfect
  power (gmpy2.iroot) it is a prime power, not a prime: skip.  Else parity 1 <=> prime.  Exact.
Variant c (certified bisection): block of K rough candidates, parity of the block; split by candidates,
  solve the left half first (recursively), the right half's parity is the xor (free); a window with K = 1
  is decided by its parity; K >= 2 with parity 0 is NOT empty-certified (0 or 2, ...) and must be split.
"""
import sys, time, math
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH16')
from winpar import window_pp_parity
from hull import Stat
import gmpy2, sympy

SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31]
Z = 31
SMALLPP = set()
for q in SMALL:
    v = q * q
    while v < 10 ** 16:
        SMALLPP.add(v); v *= q

def rough(n):
    for q in SMALL:
        if n % q == 0: return False
    return True

def is_perfect_power(n):
    for e in range(2, 60):
        r, exact = gmpy2.iroot(gmpy2.mpz(n), e)
        if exact: return True
        if r < 2: break
    return False

QUERIES = 0
def par(a, h):
    """PP(a, a+h] mod 2 with the small-prime powers removed."""
    global QUERIES
    QUERIES += 1
    v = window_pp_parity(a, h)
    for n in range(a + 1, a + h + 1):
        if n in SMALLPP: v ^= 1
    return v

def next_prime_b(p):
    prev = 0; d = 0
    while True:
        d += 1
        if not rough(p + d): continue
        if par(p + prev, d - prev):          # exactly one rough integer in the window: p+d
            if not is_perfect_power(p + d):
                return p + d
        prev = d

def next_prime_c(p, K0=None):
    """block of K0 rough candidates (default: round(ln p)/s-ish = 8), extend by blocks if empty."""
    if K0 is None: K0 = 8
    start = p
    while True:
        cands = []; d = start - p
        while len(cands) < K0:
            d += 1
            if rough(p + d): cands.append(p + d)
        r = solve(start, cands, None)
        if r is not None: return r
        start = cands[-1]

def solve(left, cands, known):
    """leftmost prime in (left, cands[-1]] among rough candidates cands; known = parity if already known."""
    if not cands: return None
    h = cands[-1] - left
    pi = par(left, h) if known is None else known
    if len(cands) == 1:
        if pi == 1 and not is_perfect_power(cands[0]): return cands[0]
        return None
    # pi == 0 with K >= 2: could be 0 or 2 or ... prime powers: must split.
    mid = len(cands) // 2
    lc, rc = cands[:mid], cands[mid:]
    pl = par(left, lc[-1] - left)
    r = solve(left, lc, pl)
    if r is not None: return r
    return solve(lc[-1], rc, pi ^ pl)

if __name__ == "__main__":
    x0 = int(float(sys.argv[1])); n = int(sys.argv[2]); variant = sys.argv[3]
    f = next_prime_b if variant == 'b' else next_prime_c
    p = int(sympy.nextprime(x0)); bad = 0; Stat.ops = 0; QUERIES = 0; t = time.time()
    for _ in range(n):
        q = f(p)
        ref = int(sympy.nextprime(p))
        if q != ref: bad += 1; print("WRONG", p, q, ref, flush=True)
        p = ref
    print(f"x0={x0:g} variant={variant} primes={n} wrong={bad} queries/prime={QUERIES/n:.2f} ops/prime={Stat.ops/n:.3g} sec/prime={(time.time()-t)/n:.2f}", flush=True)
