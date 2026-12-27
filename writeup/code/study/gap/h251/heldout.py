"""h251 held-out: C1 and C3 at semiprimes near 1e15. Run after the verdict was hashed."""
import json, random
from sympy import primerange
random.seed(99991)
BIG = list(primerange(31622700, 31622700+400000))   # ~sqrt(1e15)
SMALL = list(primerange(2, 500))
def d(f):
    r = 1
    for e in f.values(): r *= e+1
    return r
def merge(a, b):
    f = dict(a)
    for p, e in b.items(): f[p] = f.get(p, 0)+e
    return f
# C1 at the new scale: squarefree Y built from large primes, s from small primes,
# overlap forced by including one of Y's primes in s.
f1 = n1 = 0
for _ in range(1200):
    ps = random.sample(BIG, random.randint(1, 3))
    fY = {p: 1 for p in ps}
    extra = random.sample(SMALL, random.randint(1, 4))
    ov = random.sample(ps, random.randint(0, len(ps)))
    fs = {p: 1 for p in extra+ov}
    j = len(set(ps) & set(fs))
    n1 += 1
    if d(merge(fY, fs))*(4**j) != d(fY)*d(fs)*(3**j): f1 += 1
# C3 at the new scale
mults = [{p: random.randint(1, 3) for p in random.sample(SMALL, random.randint(1, 4))} for _ in range(25)]
vecs = {}
Ys = []
for _ in range(40):
    p, q = random.sample(BIG, 2)
    fY = {p: 1, q: 1}
    Ys.append(p*q)
    vecs.setdefault(tuple(d(merge(fY, fs)) for fs in mults), []).append((p, q))
exp = tuple(4*d(fs) for fs in mults)
out = {"C1_tested": n1, "C1_failures": f1, "C3_semiprimes": 40,
       "C3_distinct_vectors": len(vecs), "C3_equals_4ds": list(vecs)[0] == exp if len(vecs) == 1 else None,
       "Y_min": min(Ys), "Y_max": max(Ys)}
print(json.dumps(out, indent=1)); json.dump(out, open("heldout.json", "w"), indent=1)
