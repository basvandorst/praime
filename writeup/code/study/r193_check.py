"""Round 193 check: (1) the model's class-resolved third cumulant recomputed by brute force at H = 120 for q = 3 (all ordered
position triples in a block, with the exact block average over the starting residue; singular series from theory2.S1),
compared with r193.model's Triple/Pair construction in the character basis; (2) the block counts of the first 2e6 of the
window recounted with sympy and the character sums rebuilt, their centred third moments compared with the stored data
for that sub-window recomputed by r193.data; (3) verdicts rechecked from the json. usage: python3 r193_check.py"""
import os, json, math, cmath, itertools
import numpy as np
from sympy import primerange
import common as C, theory2 as T2, r193

res = json.load(open(os.path.join(r193.OUT, 'r193.json')))
# (1) brute force at small H: E[N_a N_b N_c] etc. as exact block averages over the start x mod q of the model densities
q = 3; Hs = 120; lam = 20.0
units, chars = r193.characters(q); phi = len(units); us = set(units)
S2, U, Vv, S3 = r193.tables(Hs + 1)
def S1(pts):
    return float(T2.S_many(np.array([sorted(set(pts))]))[0])
def N(pts):  # number of residues t mod q with all t + p units
    return sum(1 for t in range(q) if all((t + p) % q in us for p in pts))
# densities per admissible position set: rho_k = S(pts) q / (lam^k N(pts)); block average over x mod q: positions t_i = x + s_i, s_i in [1,H]
# E[N_a N_b N_c] = (1/q) sum_x sum_{s1,s2,s3 in [1,H]} [x+s_i = a_i] rho(positions), with coincident positions handled as in a simple process
k3_brute = {}
E1 = {a: Hs / (phi * lam) for a in units}
E2 = {}
for a in units:
    for b in units:
        tot = 0.0
        for x in range(q):
            for s1 in range(1, Hs + 1):
                if (x + s1) % q != a: continue
                for s2 in range(1, Hs + 1):
                    if (x + s2) % q != b: continue
                    if s1 == s2: tot += q / (phi * lam)
                    else: tot += S1([0, s2 - s1]) * q / (lam ** 2 * N([0, s2 - s1]))
        E2[(a, b)] = tot / q
print('brute-force pair moments done')
E3 = {}
Ssum = {}
for a in units:
    for b in units:
        for c in units:
            tot = 0.0
            for x in range(q):
                pos = {cl: [s for s in range(1, Hs + 1) if (x + s) % q == cl] for cl in units}
                for s1 in pos[a]:
                    for s2 in pos[b]:
                        for s3 in pos[c]:
                            pts = sorted({s1, s2, s3}); k = len(pts)
                            if k == 1: tot += q / (phi * lam)
                            elif k == 2: tot += S1([0, pts[1] - pts[0]]) * q / (lam ** 2 * N([0, pts[1] - pts[0]]))
                            else:
                                key = (pts[1] - pts[0], pts[2] - pts[0])
                                if key not in Ssum: Ssum[key] = S1([0, key[0], key[1]])
                                tot += Ssum[key] * q / (lam ** 3 * N([0, key[0], key[1]]))
            E3[(a, b, c)] = tot / q
k3 = {abc: E3[abc] - E2[(abc[0], abc[1])] * E1[abc[2]] - E2[(abc[0], abc[2])] * E1[abc[1]] - E2[(abc[1], abc[2])] * E1[abc[0]] + 2 * E1[abc[0]] * E1[abc[1]] * E1[abc[2]] for abc in E3}
_, mod = r193.model(q, S2, U, Vv, S3, lam, Hs)
worst = 0
for c in itertools.product(range(phi), repeat=3):
    val = sum(np.conj(chars[c[0]][a]) * np.conj(chars[c[1]][b]) * np.conj(chars[c[2]][cc]) * k3[(a, b, cc)] for a in units for b in units for cc in units)
    worst = max(worst, abs(val - mod[c][0]))
print('brute force vs r193.model (q = 3, H = %d, lambda = %g): max |difference| %.2e over the 8 character triples' % (Hs, lam, worst))
assert worst < 1e-8
# (2) data recount on a sub-window
L0 = res['L0']; W = 2 * 10 ** 6; H = res['H']; r193.L0, r193.L1, r193.H = L0, L0 + W, H
ps = np.array(list(primerange(L0, L0 + W)), dtype=np.int64)
for q in (3, 5):
    units, chars = r193.characters(q); X = r193.data(q)
    for i, chi in enumerate(chars):
        cnt = {a: np.bincount((ps[ps % q == a] - L0) // H, minlength=W // H).astype(float) for a in units}
        x = sum(np.conj(chi[a]) * cnt[a] for a in units); x = x - x.mean()
        assert np.allclose(x, X[i], atol=1e-9)
print('block counts and character sums of the first 2e6 agree with sympy for q = 3, 5')
# (3) verdicts
tot = next(r for r in res['q3']['rows'] if r['triple'] == [0, 0, 0])
assert res['R1_pass'] == (abs(tot['z_pred']) <= 3 and abs(tot['z_A0']) > 3)
sel = [r for r in res['q3']['rows'] if r['triple'] == [0, 1, 1]] + [r for r in res['q5']['rows'] if r['triple'] in ([0, 1, 3], [1, 1, 2])]
assert res['R2_pass'] == (all(abs(r['z_pred']) <= 3 for r in sel) and sum(1 for r in sel if abs(r['z_A0']) > 3) >= 2)
for q in (3, 5, 7):
    rows = res['q%d' % q]['rows']; nz = [r for r in rows if not r['principal_product']]
    assert res['q%d' % q]['nonprincipal_exceedances'] == sum(1 for r in nz if abs(r['data'][0]) > 3 * r['se'] or abs(r['data'][1]) > 3 * r['se'])
    for r in rows:
        assert abs((r['data'][0] - r['pred'][0]) / r['se'] - r['z_pred']) < 1e-9
print('verdicts rechecked: R1 %s R2 %s; non-principal exceedances %s' % (res['R1_pass'], res['R2_pass'], [res['q%d' % q]['nonprincipal_exceedances'] for q in (3, 5, 7)]))
print('all checks passed')
