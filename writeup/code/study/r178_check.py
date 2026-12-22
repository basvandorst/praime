"""Independent check of round 178: (1) I_5 by direct enumeration of the local averages mod 5 (no closed formula);
(2) the loop mutual information recomputed on a sub-window with sympy.primerange, plain integers and a dict-based
estimator, against r178's numpy estimator on the same sub-window; (3) the singular series behind the discrete law
recomputed in plain Python for 300 grid triples against theory2.S_many.
usage: python3 r178_check.py"""
import math, random
from fractions import Fraction
from sympy import primerange
import numpy as np
import common as C
import theory2 as T2
import r178

# (1) I_5 by enumeration: the local factor at q of S({0, a, a + b}) is (1 - nu/q)/(1 - 1/q)^3 with nu the number of
# distinct residues; of S({0, a}) it is (1 - nu/q)/(1 - 1/q)^2. With a, b uniform mod q (q odd) the information term
# at q is E[f3 ln(f3 / (f2(a) f2(b)))] over the joint measure proportional to f3, normalised: round 56's I_q.
def I_q_enum(q):
    f2 = lambda a: Fraction(q - (1 if a % q == 0 else 2), q) / Fraction(q - 1, q) ** 2
    f3 = lambda a, b: Fraction(q - len({0, a % q, (a + b) % q}), q) / Fraction(q - 1, q) ** 3
    Z = sum(f3(a, b) for a in range(q) for b in range(q)) / q ** 2
    assert Z == 1, Z                                                    # the singular series averages to 1
    return sum(float(f3(a, b)) / q ** 2 * math.log(float(f3(a, b) / (f2(a) * f2(a + b))))
               for a in range(q) for b in range(q) if f3(a, b) > 0)      # 0 ln 0 = 0 (three distinct residues at q = 3)

I5 = I_q_enum(5) / math.log(2)
print('(1) I_5 by enumeration %.6f bits, closed formula %.6f bits' % (I5, r178.I_5))
assert abs(I5 - r178.I_5) < 1e-12
print('    I_3 by enumeration %.5f bits (round 56: 0.25 bits from the prime 3 alone)' % (I_q_enum(3) / math.log(2)))

# (2) sub-window MI, two estimators
L0, W = 10 ** 9, 20_000_000
ps = [p for p in primerange(L0, L0 + W) if p % 10 == 1]
g = [q - p for p, q in zip(ps, ps[1:])]
joint = {}; m1 = {}; m2 = {}
for x, y in zip(g, g[1:]):
    joint[(x, y)] = joint.get((x, y), 0) + 1; m1[x] = m1.get(x, 0) + 1; m2[y] = m2.get(y, 0) + 1
N = len(g) - 1
H = lambda d: -sum(c / N * math.log2(c / N) for c in d.values())
I_plain = H(m1) + H(m2) - H(joint) + ((len(m1) - 1) + (len(m2) - 1) - (len(joint) - 1)) / (2 * N * math.log(2))
P = np.nonzero(C.primes_mask(L0, W))[0].astype(np.int64) + L0; Q = P[P % 10 == 1]
acc = {}; r178.add_pairs(acc, np.diff(Q)); I_np, N_np, cells = r178.mi_data(acc)
print('(2) loop 1 in [1e9, 1e9 + 2e7): %d pairs; MI plain Python %.6f bits, r178 estimator %.6f bits' % (N, I_plain, I_np))
assert N == N_np and abs(I_plain - I_np) < 1e-9

# (3) singular series of 300 grid triples in plain Python against theory2.S_many
random.seed(178)
lam = 20.8; G = int(120 * lam) // 10 * 10
triples = []
while len(triples) < 300:
    a = random.randrange(10, G, 10); b = random.randrange(10, G, 10)
    if a + b <= G:
        triples.append((0, a, a + b))
def S_plain(t):
    out = 1.0
    for q in primerange(2, max(t) + 1):
        nu = len({x % q for x in t}); out *= (1 - nu / q) / (1 - 1 / q) ** 3
    # tail beyond max(t): every prime q > span has nu = 3, product of (1 - 3/q)/(1 - 1/q)^3 over q > span
    for q in primerange(max(t) + 1, 2_000_000):
        out *= (1 - 3 / q) / (1 - 1 / q) ** 3
    return out
S1 = np.array([S_plain(t) for t in triples]); S2 = T2.S_many(np.array(triples))
rel = np.max(np.abs(S1 / np.where(S2 > 0, S2, 1) - 1)[S2 > 0])
print('(3) singular series of 300 grid triples: largest relative difference plain Python vs theory2 %.1e (zeros agree: %s)' %
      (rel, bool(np.all((S1 == 0) == (S2 == 0)))))
assert rel < 1e-6
