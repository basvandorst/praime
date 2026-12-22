"""Round 190 check: (1) recount the class shares mod 3, 5, 7 of consecutive-prime gaps in the first 2e6 of the window with sympy's
primerange and plain integers, compare with r190's sieve on the same sub-window; (2) recompute law (D) for p = 3 from the
multiplicative formula S(d) = 2 C2 prod_{p | d, p > 2} (p-1)/(p-2) (plain Python) at the json's lambda; (3) recheck the
z-scores and the R1/R2/R3 verdicts in the json. usage: python3 r190_check.py [r190_1e9.json]"""
import sys, os, json, math
import numpy as np
from sympy import primerange, factorint
import common as C

name = sys.argv[1] if len(sys.argv) > 1 else 'r190_1e9.json'
res = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study', name)))
# (1)
A = res['L0']; B = A + 2 * 10 ** 6
ps = list(primerange(A, B)); g = [b - a for a, b in zip(ps, ps[1:])]
P = np.nonzero(C.primes_mask(A, B - A))[0] + A; g2 = np.diff(P)
assert len(g) == len(g2) and all(int(x) == y for x, y in zip(g2, g)), 'sieve and sympy disagree'
for q in (3, 5, 7):
    c = [sum(1 for x in g if x % q == a) / len(g) for a in range(q)]
    se = math.sqrt(c[0] * (1 - c[0]) / len(g))
    print('sub-window mod %d: share of class 0 %.5f (se %.5f), full-window value in json %.5f' % (q, c[0], se, res['data'][str(q)][0]))
    assert abs(c[0] - res['data'][str(q)][0]) < 4 * se
# (2)
lam = res['lambda']; H = res['H']; C2 = 0.66016181584686957393
def S(d):
    s = 2 * C2
    for p in factorint(d):
        if p > 2:
            s *= (p - 1) / (p - 2)
    return s
w = {d: S(d) * math.exp(-d / lam) for d in range(2, H + 1, 2)}; Z = sum(w.values())
for q in (3, 5, 7):
    v = sum(x for d, x in w.items() if d % q == 0) / Z
    assert abs(v - res['discrete'][str(q)][0]) < 1e-9, (q, v, res['discrete'][str(q)][0])
print('law (D) recomputed from the multiplicative formula: agrees to 1e-9 for p = 3, 5, 7')
# (3)
n = res['gaps']; r1 = r2 = True
for q in (3, 5, 7):
    p0 = res['data'][str(q)][0]; se = math.sqrt(p0 * (1 - p0) / n)
    zc = (p0 - res['cond'][str(q)][0]) / se; zd = (p0 - res['discrete'][str(q)][0]) / se
    assert abs(zc - res['z_cond_%d' % q]) < 1e-6 and abs(zd - res['z_disc_%d' % q]) < 1e-6
    r1 &= abs(zc) <= 3; r2 |= abs(zd) > 3
assert r1 == res['R1_pass'] and r2 == res['R2_pass']
p0 = res['pair_event_data']; se = math.sqrt(p0 * (1 - p0) / res['pairs_kept']); pc = res['pair_event_cond1']; pd = res['pair_event_discrete']
assert res['R3_pass'] == ((abs(p0 - pc) <= 3 * se or abs(p0 - pc) <= 0.002) and abs(p0 - pc) < abs(p0 - pd))
print('verdicts rechecked: R1 %s R2 %s R3 %s; 2D event data - cond1 %+.5f (se %.5f), data - discrete %+.5f' % (r1, r2, res['R3_pass'], p0 - pc, se, p0 - pd))
print('all checks passed for', name)
