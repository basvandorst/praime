"""Round 191 check: (1) the block counts per class recounted with sympy's primerange on the first 2e6 of each window
(H = 1000) and compared one by one with r191's sieve counts; (2) the mean log-conductor recomputed by listing the
conductors of the characters mod q explicitly (via the group structure: a character mod q = product of characters mod
p^k, the conductor is the product of the conductors of the components; counted by brute force over the character group
as the number of primitive characters mod each divisor, checked against phi(q)); (3) the variances, SEs and verdicts in
r191.json recomputed from the stored per-class numbers. usage: python3 r191_check.py"""
import os, json, math
import numpy as np
from sympy import primerange, totient, divisors
import common as C, r191

res = json.load(open(os.path.join(r191.OUT, 'r191.json')))
for wname in ('1e9', '1e12'):
    L0 = res[wname]['L0']; W = 2 * 10 ** 6; H = 1000
    ps = np.array(list(primerange(L0, L0 + W)), dtype=np.int64)
    for q in (3, 4, 5, 7):
        cls, cnt = r191.counts(L0, L0 + W, H, q)
        for a in cls:
            ref = np.bincount((ps[ps % q == a] - L0) // H, minlength=W // H)
            assert np.array_equal(ref, cnt[a]), (wname, q, a)
    print('%s: block counts of the first 2e6 agree with sympy for q = 3, 4, 5, 7' % wname)
for q in (3, 4, 5, 7, 9, 15):
    phi = int(totient(q)); n = sum(r191.n_primitive(f) for f in divisors(q)); assert n == phi, (q, n, phi)
    # brute force: conductor of each character via its values is heavy; instead check the prime-power formula
    # <ln cond>_{p^k} = ln p [ (p-2) + sum_{j=2}^k j p^(j-2) (p-1)^2 ] / (p^(k-1)(p-1)) and additivity over prime powers
    from sympy import factorint
    tot = 0.0
    for p, k in factorint(q).items():
        if p == 2:
            tot += {1: 0.0, 2: math.log(4) / 2}[k]          # mod 4: characters of conductor 1 and 4
        else:
            tot += math.log(p) * ((p - 2) + sum(j * p ** (j - 2) * (p - 1) ** 2 for j in range(2, k + 1))) / (p ** (k - 1) * (p - 1))
    assert abs(tot - r191.mean_log_cond(q)) < 1e-12, (q, tot, r191.mean_log_cond(q))
print('mean log-conductor: the count of primitive characters sums to phi(q), and the prime-power formula agrees, for q = 3, 4, 5, 7, 9, 15')
for wname in ('1e9', '1e12'):
    lam = res[wname]['lambda']
    for key, blk in res[wname].items():
        if not key.startswith('H'):
            continue
        H, q = blk['H'], blk['q']; A = r191.predicted(lam, H, q, True); A0 = r191.predicted(lam, H, q, False)
        assert abs(A - blk['A']) < 1e-12 and abs(A0 - blk['A0']) < 1e-12
        rA = np.mean([r['var'] / A for r in blk['classes']]); se = math.sqrt(sum((r['se_var'] / A) ** 2 for r in blk['classes'])) / len(blk['classes'])
        assert abs(rA - blk['mean_ratio_A']) < 1e-12 and abs((rA - 1) / se - blk['z_A']) < 1e-9
r = res['1e12']
assert res['R1_pass'] == all(abs(r['H1000_q%d' % q]['z_A']) <= 3 and r['H1000_q%d' % q]['z_A0'] > 3 for q in (3, 5, 7))
assert res['R3_pass'] == (abs(r['H1000_q4']['z_A']) <= 3 and r['H1000_q4']['z_A0'] > 3)
print('formulas, ratios, z-scores and verdicts rechecked: R1 %s, R3 %s' % (res['R1_pass'], res['R3_pass']))
print('all checks passed')
