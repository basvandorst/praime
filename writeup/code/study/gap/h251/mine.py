"""h251 / idea 27: does a divisor-count oracle factor?
Exact integers only. Every Y is CONSTRUCTED from known primes: this script
never factors anything, so no result here depends on a factoring routine.
"""
import json, random, math
from sympy import primerange, integer_nthroot, isprime

random.seed(20261227)

PRIMES_SMALL = list(primerange(2, 500))
PRIMES_MID = list(primerange(10**3, 10**4))
PRIMES_BIG = list(primerange(10**6, 10**6 + 60000))

def d_from_factors(fac):
    """fac: dict prime -> exponent. Exact divisor count."""
    r = 1
    for e in fac.values():
        r *= e + 1
    return r

def merge(f1, f2):
    f = dict(f1)
    for p, e in f2.items():
        f[p] = f.get(p, 0) + e
    return f

def value(fac):
    v = 1
    for p, e in fac.items():
        v *= p ** e
    return v

out = {}

# ---- C1: group-testing identity, squarefree case --------------------------
fail1 = 0
n1 = 0
jdist = {}
for _ in range(2500):
    kY = random.randint(1, 4)
    pool = random.sample(PRIMES_SMALL, 12)
    PY = pool[:kY]
    ks = random.randint(1, 5)
    # s drawn so that it overlaps P(Y) sometimes
    overlap = random.randint(0, min(kY, ks))
    Ps = random.sample(PY, overlap) + random.sample([p for p in pool if p not in PY], ks - overlap)
    fY = {p: 1 for p in PY}
    fs = {p: 1 for p in Ps}
    j = len(set(PY) & set(Ps))
    jdist[j] = jdist.get(j, 0) + 1
    lhs = d_from_factors(merge(fY, fs)) * (4 ** j)
    rhs = d_from_factors(fY) * d_from_factors(fs) * (3 ** j)
    n1 += 1
    if lhs != rhs:
        fail1 += 1
out["C1"] = {"tested": n1, "failures": fail1, "j_distribution": jdist}

# ---- C2: collapse identity, general Y and s -------------------------------
fail2 = 0
n2 = 0
for _ in range(2500):
    kY = random.randint(1, 4)
    pool = random.sample(PRIMES_SMALL, 12)
    PY = pool[:kY]
    fY = {p: random.randint(1, 4) for p in PY}
    ks = random.randint(1, 4)
    overlap = random.randint(0, min(kY, ks))
    Ps = random.sample(PY, overlap) + random.sample([p for p in pool if p not in PY], ks - overlap)
    fs = {p: random.randint(1, 3) for p in Ps}
    S = set(fs)
    lhs = d_from_factors(merge(fY, fs))
    num = 1
    for p in S:
        num *= fY.get(p, 0) + fs[p] + 1
    den = 1
    for p in S:
        den *= fY.get(p, 0) + 1
    # d(Ys) = num * d(Y) / den, exact in integers
    n2 += 1
    if lhs * den != num * d_from_factors(fY):
        fail2 += 1
out["C2"] = {"tested": n2, "failures": fail2}

# ---- C3: semiprime answer vector is identical across Y --------------------
# 40 semiprimes at ~1e12 from distinct large primes; one fixed multiplier list.
mults = []
for _ in range(25):
    ks = random.randint(1, 4)
    Ps = random.sample(PRIMES_SMALL, ks)
    mults.append({p: random.randint(1, 3) for p in Ps})
vectors = {}
semis = []
for _ in range(40):
    p, q = random.sample(PRIMES_BIG, 2)
    fY = {p: 1, q: 1}
    semis.append((p, q, value(fY)))
    vec = tuple(d_from_factors(merge(fY, fs)) for fs in mults)
    vectors.setdefault(vec, []).append((p, q))
expected = tuple(4 * d_from_factors(fs) for fs in mults)
out["C3"] = {
    "semiprimes": len(semis),
    "distinct_answer_vectors": len(vectors),
    "vector_equals_4ds": list(vectors)[0] == expected if len(vectors) == 1 else None,
    "sample_Y": semis[0][2],
    "multipliers": len(mults),
}

# ---- C4: bits per query (registered against the brief) --------------------
# maximal order of d: compare log2 d(n) with log2 log2 n on highly composite n
ratios = []
hc = []
n = 1
for p in PRIMES_SMALL[:12]:
    n *= p
    if n > 10 ** 14:
        break
    if n >= 16:          # log2 log2 n must be positive
        hc.append(n)
for N in hc:
    f = {}
    m = N
    for p in PRIMES_SMALL:
        while m % p == 0:
            f[p] = f.get(p, 0) + 1
            m //= p
    dv = d_from_factors(f)
    ratios.append({"n": N, "d": dv, "log2d": math.log2(dv),
                   "log2log2n": math.log2(math.log2(N)),
                   "ratio": math.log2(dv) / math.log2(math.log2(N))})
out["C4"] = {"points": ratios, "max_ratio": max(r["ratio"] for r in ratios)}

# ---- C5: query bit length vs number of primes tested ----------------------
c5 = []
for lo, hi in ((100, 10 ** 4), (10 ** 4, 10 ** 5), (10 ** 5, 10 ** 6)):
    ps = list(primerange(lo, hi))[:4000]
    s = 1
    for p in ps:
        s *= p
    bits = s.bit_length()
    c5.append({"range": [lo, hi], "m": len(ps), "bits": bits,
               "bits_per_prime": bits / len(ps)})
out["C5"] = c5

# ---- C6: d(Y) = 4 splits into pq and p^3 ----------------------------------
mis = 0
tested = 0
for _ in range(300):
    if random.random() < 0.5:
        p, q = random.sample(PRIMES_MID, 2)
        Y = p * q
        is_cube = False
    else:
        p = random.choice(PRIMES_MID)
        Y = p ** 3
        is_cube = True
    assert d_from_factors({p: 3} if is_cube else {p: 1, q: 1}) == 4
    r, exact = integer_nthroot(Y, 3)
    tested += 1
    if exact != is_cube:
        mis += 1
out["C6"] = {"tested": tested, "misclassified": mis}

# ---- C7: control -- phi and sigma DO factor semiprimes ---------------------
f7 = 0
n7 = 0
for _ in range(200):
    p, q = random.sample(PRIMES_BIG, 2)
    N = p * q
    for tot, shift in ((( p - 1) * (q - 1), +1), ((p + 1) * (q + 1), -1)):
        # phi: p+q = N - phi + 1 ; sigma: p+q = sigma - N - 1
        s = N - tot + 1 if shift == 1 else tot - N - 1
        disc = s * s - 4 * N
        r, exact = integer_nthroot(disc, 2)
        n7 += 1
        if not exact or (s + r) % 2 or {(s + r) // 2, (s - r) // 2} != {p, q}:
            f7 += 1
out["C7"] = {"tested": n7, "failures": f7}

print(json.dumps(out, indent=1, default=str))
json.dump(out, open("main.json", "w"), indent=1, default=str)
