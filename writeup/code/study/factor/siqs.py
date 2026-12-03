"""
Round 15: Self-Initializing Quadratic Sieve (SIQS) -- our own implementation.
Relation: (a x + b)^2 == Q(x) = a*g(x) (mod N),  g(x) = a x^2 + 2 b x + c, c=(b^2-N)/a.
We sieve g(x) (size ~ M*sqrt(N/2)) for B-smoothness over the factor base FB = {p <= B : (N|p)=1} u {2,-1}.
One a = product of s FB primes is reused for 2^(s-1) polynomials (b = sum +-B_i): self-initialization.
Full relations only in this baseline version (no large primes yet -- that's the RC16 lever).

GF(2) nullspace -> subset S with prod Q(x) a perfect square -> X=prod(a x+b), Y=sqrt(prod Q) -> gcd(X-Y,N).

Usage:  python3 siqs.py <N>            factor one N (verbose)
        python3 siqs.py bench          run the correctness+baseline bench
"""
import math, random, sys, time
from math import isqrt, gcd
import numpy as np
from sympy import isprime, nextprime

# ---------- number theory ----------
def legendre(a, p):
    return pow(a % p, (p - 1) // 2, p)

def tonelli(n, p):
    """sqrt of n mod p, p odd prime, n a QR. Returns r with r^2==n (mod p)."""
    n %= p
    if n == 0: return 0
    if p == 2: return n
    if legendre(n, p) != 1: raise ValueError("not a QR")
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    # Tonelli-Shanks
    q = p - 1; s = 0
    while q % 2 == 0: q //= 2; s += 1
    z = 2
    while legendre(z, p) != p - 1: z += 1
    m = s; c = pow(z, q, p); t = pow(n, q, p); r = pow(n, (q + 1) // 2, p)
    while t != 1:
        t2 = t; i = 0
        while t2 != 1:
            t2 = t2 * t2 % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i; c = b * b % p; t = t * c % p; r = r * b % p
    return r

def modinv(a, p):
    return pow(a % p, p - 2, p)

# ---------- sieve primes ----------
def primes_upto(B):
    sieve = np.ones(B + 1, dtype=bool); sieve[:2] = False
    for i in range(2, isqrt(B) + 1):
        if sieve[i]: sieve[i*i::i] = False
    return np.nonzero(sieve)[0].tolist()

# ---------- parameters by bit length ----------
def params(N):
    bits = N.bit_length()
    # (B, M, s) tuned roughly for MPQS/SIQS; FB grows with N, interval M, #a-primes s
    table = [
        (40,  2000,   20000, 4),
        (50,  4000,   24000, 5),
        (60,  10000,  32000, 5),
        (70,  25000,  48000, 6),
        (80,  50000,  80000, 7),
        (90,  120000, 140000, 8),
        (100, 250000, 220000, 8),
    ]
    for bb, B, M, s in table:
        if bits <= bb:
            return B, M, s
    return 500000, 350000, 9

# ---------- SIQS core ----------
def siqs(N, verbose=False, B=None, M=None, s_target=None, time_limit=600):
    t0 = time.time()
    Bp, Mp, sp = params(N)
    if B is None: B = Bp
    if M is None: M = Mp
    if s_target is None: s_target = sp

    # factor base
    fb = []           # list of primes p with (N|p)=1
    troot = []        # sqrt(N) mod p
    logp = []
    for p in primes_upto(B):
        if p == 2:
            continue
        if legendre(N, p) == 1:
            fb.append(p)
            troot.append(tonelli(N, p))
            logp.append(round(math.log2(p)))
    nfb = len(fb)
    fb_arr = np.array(fb, dtype=np.int64)
    log_arr = np.array(logp, dtype=np.float64)
    need = nfb + 20          # relations needed (extra margin for dependencies)
    if verbose:
        print(f"  N={N} ({len(str(N))} digits)  B={B} M={M} |FB|={nfb} need~{need} s={s_target}")

    sqrtN = isqrt(N)
    target_a = max(1, isqrt(2 * N) // M)   # ideal a ~ sqrt(2N)/M

    relations = []   # each: (parity_mask:int, Avalue:int(=ax+b), Qval:int(full Q(x)=a*g))
    # We also store full factorization exponents to build Y exactly at the end.
    rel_facts = []   # dict prime->exp for Q(x) (incl a's primes and -1 as prime 'index -1')

    rng = random.Random(12345)

    # choose candidate a-primes: FB primes in a band near target_a^(1/s)
    # pick from mid-range of FB to keep a close to target_a
    def pick_a():
        # geometric target per prime
        if s_target < 2:
            # single prime a
            idx = min(range(nfb), key=lambda i: abs(fb[i]-target_a))
            return [idx]
        per = target_a ** (1.0 / s_target)
        # candidate pool: primes within factor ~3 of per, index-based
        lo = per / 3; hi = per * 3
        pool = [i for i in range(nfb) if lo <= fb[i] <= hi]
        if len(pool) < s_target:
            # widen: use primes around the geometric position
            center = min(range(nfb), key=lambda i: abs(math.log(max(fb[i],2)) - math.log(per)))
            pool = list(range(max(0, center - 40), min(nfb, center + 40)))
        # choose s distinct, product closest to target_a
        best = None
        for _ in range(30):
            cand = rng.sample(pool, min(s_target, len(pool)))
            prod = 1
            for i in cand: prod *= fb[i]
            score = abs(math.log(prod) - math.log(target_a))
            if best is None or score < best[0]:
                best = (score, cand)
        return best[1]

    sieve_len = 2 * M + 1
    # threshold: full-smooth g(x) has sum log2 ~ log2(|g|) ~ log2(M*sqrt(N/2)); allow margin
    base_target = math.log2(M) + 0.5 * math.log2(N / 2)
    margin = 1.0 * math.log2(B) + 8   # tolerate small missed primes + log rounding
    threshold = base_target - margin

    npolys = 0
    while len(relations) < need:
        if time.time() - t0 > time_limit:
            if verbose: print(f"  TIME LIMIT hit with {len(relations)}/{need} relations")
            return None
        a_idx = pick_a()
        a = 1
        for i in a_idx: a *= fb[i]
        a_idx_set = set(a_idx)
        # B_i values: B_i = (a/q_i) * ( troot_i * inv(a/q_i mod q_i) mod q_i )
        Bvals = []
        for i in a_idx:
            q = fb[i]
            aq = a // q
            gamma = (troot[i] * modinv(aq % q, q)) % q
            if gamma > q // 2: gamma = q - gamma
            Bvals.append(aq * gamma)
        s = len(a_idx)
        # precompute a^{-1} mod p for all FB primes (needed for sieve roots)
        ainv = [modinv(a % p, p) if a % p != 0 else 0 for p in fb]
        # enumerate all 2^(s-1) b-values: b = sum eps_i B_i, eps in {+1,-1}, fix eps_0=+1
        num_b = 1 << (s - 1)
        for mask in range(num_b):
            b = Bvals[0]
            for j in range(1, s):
                b += Bvals[j] if (mask >> (j - 1)) & 1 else -Bvals[j]
            b %= a
            # ensure b^2 == N mod a
            c = (b * b - N) // a   # exact since b^2==N mod a
            npolys += 1
            # build sieve
            sieve = np.zeros(sieve_len, dtype=np.float32)
            for i in range(nfb):
                p = fb[i]
                if a % p == 0:
                    continue  # a-prime: divides every Q, handled separately
                ai = ainv[i]; tp = troot[i]
                # roots of g(x)=0 mod p: x == ai*(+-tp - b) mod p
                r1 = (ai * (tp - b)) % p
                r2 = (ai * (-tp - b)) % p
                lp = log_arr[i]
                start1 = (r1 + M) % p
                sieve[start1::p] += lp
                if r2 != r1:
                    start2 = (r2 + M) % p
                    sieve[start2::p] += lp
            # scan survivors
            cand = np.nonzero(sieve >= threshold)[0]
            for ci in cand:
                x = int(ci) - M
                gx = a * x * x + 2 * b * x + c      # = g(x)
                Q = a * gx                           # = (a x + b)^2 - N
                if Q == 0: continue
                # factor Q over FB (incl sign)
                val = Q
                fact = {}
                if val < 0:
                    fact[-1] = 1; val = -val
                # divide a's primes first
                for i in a_idx:
                    p = fb[i]
                    e = 0
                    while val % p == 0: val //= p; e += 1
                    if e: fact[p] = fact.get(p, 0) + e
                # divide remaining FB primes (targeted would be faster; full for correctness)
                for i in range(nfb):
                    p = fb[i]
                    if val % p == 0:
                        e = 0
                        while val % p == 0: val //= p; e += 1
                        fact[p] = fact.get(p, 0) + e
                    if val == 1: break
                if val != 1:
                    continue   # not fully smooth (large cofactor) -> drop (baseline: no large primes)
                Aval = a * x + b
                # parity mask over FB index space: index 0 = sign(-1), then fb primes 1..nfb
                mask_bits = 0
                if fact.get(-1, 0) & 1: mask_bits |= 1
                for i in range(nfb):
                    p = fb[i]
                    if fact.get(p, 0) & 1:
                        mask_bits |= (1 << (i + 1))
                relations.append((mask_bits, Aval % N, fact))
                if len(relations) >= need:
                    break
            if len(relations) >= need:
                break

    if verbose:
        print(f"  collected {len(relations)} relations from {npolys} polynomials in {time.time()-t0:.1f}s")

    # ---------- GF(2) linear algebra ----------
    f = gf2_nullspace([r[0] for r in relations])
    if verbose:
        print(f"  nullspace: {len(f)} dependencies")
    for subset in f:
        # X = prod Aval ; Y = prod p^(sumexp/2)
        idxs = [i for i in range(len(relations)) if (subset >> i) & 1]
        if not idxs: continue
        X = 1
        total = {}
        for i in idxs:
            _, Aval, fact = relations[i]
            X = X * Aval % N
            for p, e in fact.items():
                total[p] = total.get(p, 0) + e
        Y = 1
        ok = True
        for p, e in total.items():
            if e % 2 != 0: ok = False; break
            if p == -1: continue
            Y = Y * pow(p, e // 2, N) % N
        if not ok: continue
        for cand in (gcd(X - Y, N), gcd(X + Y, N)):
            if 1 < cand < N:
                return cand, N // cand
    return None

def a_idx_set_primes(a_idx, fb):
    return set()  # placeholder (kept for clarity; a-primes already handled above)

def gf2_nullspace(masks):
    """Return list of subset-bitmasks (over relation indices) whose XOR of masks == 0."""
    m = len(masks)
    # augment: high bits = fb parity vector, low m bits = identity
    rows = [(masks[i] << m) | (1 << i) for i in range(m)]
    pivots = {}
    for r in rows:
        cur = r
        hp = cur >> m
        while hp:
            lead = hp.bit_length() - 1
            if lead in pivots:
                cur ^= pivots[lead]
                hp = cur >> m
            else:
                pivots[lead] = cur
                break
    deps = []
    for r in rows:
        cur = r
        hp = cur >> m
        while hp:
            lead = hp.bit_length() - 1
            if lead in pivots and pivots[lead] != cur:
                cur ^= pivots[lead]
                hp = cur >> m
            else:
                break
        if (cur >> m) == 0:
            deps.append(cur & ((1 << m) - 1))
    # dedup / drop empty
    seen = set(); out = []
    for d in deps:
        if d and d not in seen:
            seen.add(d); out.append(d)
    return out

# ---------- drivers ----------
def randprime(bits, rng):
    while True:
        x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if isprime(x): return x

if __name__ == "__main__":
    if len(sys.argv) >= 2 and sys.argv[1] == "bench":
        rng = random.Random(2026)
        print("== SIQS correctness + baseline bench ==")
        for bits in (20, 24, 28, 32, 36):
            p = randprime(bits, rng); q = randprime(bits, rng)
            N = p * q
            t0 = time.time()
            res = siqs(N, verbose=True, time_limit=120)
            dt = time.time() - t0
            if res:
                f1, f2 = res
                ok = (f1 * f2 == N) and isprime(f1) and isprime(f2)
                print(f"  -> {2*bits}-bit N={N}: {f1} * {f2}  OK={ok}  {dt:.1f}s\n")
            else:
                print(f"  -> {2*bits}-bit N={N}: FAILED in {dt:.1f}s\n")
    elif len(sys.argv) >= 2:
        N = int(sys.argv[1])
        res = siqs(N, verbose=True)
        print("result:", res)
    else:
        print(__doc__)
