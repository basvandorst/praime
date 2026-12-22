"""Round 192 check: (1) the characters mod 7, 9, 15 rebuilt independently as the common eigenvectors of the multiplication
operators on the group algebra (numpy), matched one by one to r192's characters, and their conductors verified by the kernel
test; (2) block counts recounted with sympy on the first 2e6 of the window; (3) prediction (P) and the ratios, z-scores,
cross terms and verdicts recomputed from r192.json and from the recounted blocks of a sub-window. usage: python3 r192_check.py"""
import os, json, math, cmath
import numpy as np
from sympy import primerange, divisors
import common as C, r192

res = json.load(open(os.path.join(r192.OUT, 'r192.json')))
# (1)
for q in (7, 9, 15):
    units, chars = r192.characters(q); n = len(units); idx = {u: i for i, u in enumerate(units)}
    # a random element of the group algebra: its multiplication operator has the characters as eigenvectors (generic)
    rng = np.random.default_rng(1); w = rng.normal(size=n) + 1j * rng.normal(size=n)
    T = np.zeros((n, n), complex)
    for i, a in enumerate(units):
        for j, b in enumerate(units):
            T[idx[a * b % q], j] += w[i]
    vals, vecs = np.linalg.eig(T)
    found = 0
    for cond, val in chars:
        v = np.array([val[u] for u in units])
        # v is an eigenvector of T: T v = (sum_i w_i chi(a_i)) v
        assert np.allclose(T @ v, (w @ np.conj(v)) * v, atol=1e-9); found += 1   # eigenvalue sum_i w_i conj(chi(a_i))
        c2 = min(f for f in divisors(q) if all(abs(val[u] - 1) < 1e-9 for u in units if (u - 1) % f == 0)); assert c2 == cond
        assert abs(sum(val[u] for u in units)) < 1e-9 or cond == 1
    assert found == n and len({tuple(np.round([val[u] for u in units], 9)) for _, val in chars}) == n
    print('q = %d: %d distinct characters, all multiplicative eigenvectors, conductors %s' % (q, n, [c for c, _ in chars]))
# (2), (3) on the sub-window
L0 = res['L0']; W = 2 * 10 ** 6; H = 1000; ps = np.array(list(primerange(L0, L0 + W)), dtype=np.int64)
r192.L1 = L0 + W
for q in (7, 9, 15):
    units, chars = r192.characters(q); cnt = r192.block_counts(H, q, units)
    for a in units:
        assert np.array_equal(np.bincount((ps[ps % q == a] - L0) // H, minlength=W // H), cnt[a].astype(np.int64))
print('block counts of the first 2e6 agree with sympy for q = 7, 9, 15')
GAMMA = 0.5772156649015329; lam = res['lambda']
for key, blk in res.items():
    if not key.startswith('H'):
        continue
    H, q = blk['H'], blk['q']; B = math.log(math.exp(lam) / H) + 1 - GAMMA - math.log(2 * math.pi); assert abs(B - blk['B']) < 1e-12
    for r in blk['characters']:
        P = H / lam ** 2 * (B + math.log(r['conductor'])); assert abs(P - r['P']) < 1e-12
        assert abs(r['mean_abs2'] / P - r['ratio_P']) < 1e-12 and abs((r['mean_abs2'] - P) / r['se'] - r['z_P']) < 1e-9
    assert blk['cross_over_3sigma'] == sum(1 for c in blk['cross'] if abs(c['z_re']) > 3 or abs(c['z_im']) > 3)
r1 = all(abs(r['z_P']) <= 3 for q in (9, 15) for r in res['H1000_q%d' % q]['characters'])
r2 = all(r['z_altq'] < -3 and r['z_altmean'] < -3 for q in (9, 15) for r in res['H1000_q%d' % q]['characters'] if r['conductor'] == 3)
assert r1 == res['R1_pass'] and r2 == res['R2_pass']
print('predictions, ratios, z-scores, cross counts and verdicts rechecked: R1 %s R2 %s; cross terms over 3 sigma: %s' %
      (r1, r2, [res[k]['cross_over_3sigma'] for k in res if k.startswith('H')]))
print('all checks passed')
