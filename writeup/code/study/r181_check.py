"""Independent check of round 181: (1) the local terms J_3, J_5, J_7 by direct enumeration of round 58's formula
J_p = E_{a,b,c mod p}[ f4 ln( f4 f2(b) / (f3(a,b) f3(b,c)) ) ] with f_k the local factor (1 - nu/p)/(1 - 1/p)^k of the
residue pattern (no closed form used), against r58_theory.json, and the ladder of limits; (2) the class-1 raw J of
modulus 10 in a sub-window of 2e7 at 1e9 recounted with sympy.primerange and a plain-Python estimator against r181's
numpy estimator; (3) the conditional shuffle control keeps both pair tables (g1, g2) and (g2, g3) exactly.
usage: python3 r181_check.py"""
import math, json, os
from fractions import Fraction
import numpy as np
from sympy import primerange
import common as C
import r58

OUT = r58.OUT
TH = json.load(open(os.path.join(OUT, 'r58_theory.json')))

def J_enum(p):
    f = lambda pts, k: Fraction(p - len({x % p for x in pts}), p) / Fraction(p - 1, p) ** k
    tot = 0.0
    for a in range(p):
        for b in range(p):
            for c in range(p):
                f4 = f((0, a, a + b, a + b + c), 4)
                if f4 == 0:
                    continue
                tot += float(f4) / p ** 3 * math.log(float(f4 * f((0, b), 2) / (f((0, a, a + b), 3) * f((0, b, b + c), 3))))
    return tot
for p in (3, 5, 7):
    assert abs(J_enum(p) - TH['J_%d' % p]) < 1e-12, (p, J_enum(p), TH['J_%d' % p])
print('(1) J_3, J_5, J_7 by enumeration: %.6f, %.6f, %.6f nats, equal to r58_theory.json' % (J_enum(3), J_enum(5), J_enum(7)))
Jinf = TH['J_inf_bits']; L = math.log(2)
print('    ladder of limits: primes %.5f, mod 7 %.5f, mod 10 %.5f, mod 3 %.5f, mod 30 %.5f bits' %
      (Jinf, Jinf - J_enum(7) / L, Jinf - J_enum(5) / L, Jinf - J_enum(3) / L, Jinf - (J_enum(3) + J_enum(5)) / L))
for q in (3, 7, 10, 30):
    d = json.load(open(os.path.join(OUT, 'r181_q%d_1e9.json' % q)))
    want = Jinf - sum(J_enum(p) for p in (3, 5, 7) if q % p == 0) / L
    assert abs(d['J_limit'] - want) < 1e-9
print('    equal to the stored limits')

# (2) sub-window recount
L0, W = 10 ** 9, 20_000_000
cl = [p for p in primerange(L0, L0 + W) if p % 10 == 1]
g = [b - a for a, b in zip(cl, cl[1:])]
N = len(g) - 2
c3 = {}; c12 = {}; c23 = {}; c2 = {}
for x, y, z in zip(g, g[1:], g[2:]):
    c3[(x, y, z)] = c3.get((x, y, z), 0) + 1; c12[(x, y)] = c12.get((x, y), 0) + 1; c23[(y, z)] = c23.get((y, z), 0) + 1; c2[y] = c2.get(y, 0) + 1
Hmm = lambda d: -sum(v / N * math.log2(v / N) for v in d.values()) + (len(d) - 1) / (2 * N * math.log(2))
J_plain = Hmm(c12) + Hmm(c23) - Hmm(c2) - Hmm(c3)
P = np.nonzero(C.primes_mask(L0, W))[0].astype(np.int64) + L0; gg = np.diff(P[P % 10 == 1])
k = (gg[:-2] * r58.SH + gg[1:-1]) * r58.SH + gg[2:]; v, c = np.unique(k, return_counts=True)
J_np = r58.cmi_from_triples(v, c.astype(float))
assert len(gg) == len(g) and abs(J_plain - J_np) < 1e-9
print('(2) mod 10 class 1 in [1e9, 1e9 + 2e7): %d triples, raw J plain Python %.6f = r58 estimator %.6f bits' % (N, J_plain, J_np))

# (3) the conditional shuffle keeps both pair tables
rng = np.random.default_rng(1)
g1, g2, g3 = gg[:-2], gg[1:-1], gg[2:].copy()
order = np.argsort(g2, kind='stable'); b = np.flatnonzero(np.diff(g2[order])) + 1
for lo, hi in zip(np.concatenate([[0], b]), np.concatenate([b, [len(order)]])):
    idx = order[lo:hi]; g3[idx] = g3[rng.permutation(idx)]
def table(a, b_):
    v, c = np.unique(a.astype(np.int64) * r58.SH + b_, return_counts=True); return dict(zip(v.tolist(), c.tolist()))
assert table(g2, gg[2:]) == table(g2, g3) and table(g1, g2) == table(g1, g2)
print('(3) conditional shuffle: the (g2, g3) and (g1, g2) tables are unchanged; shuffled raw J = %.5f bits (true 0): the estimator bias at this size' %
      r58.cmi_from_triples(*np.unique((g1.astype(np.int64) * r58.SH + g2) * r58.SH + g3, return_counts=True)))
