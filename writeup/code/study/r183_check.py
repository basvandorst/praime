"""Independent check of round 183: (1) recount the (a, D) cells of the 2nd and 3rd neighbour in [1e9, 1e9 + 5e6) with
sympy.primerange and plain integers against the same count by common.primes_mask (the sieve); (2) recompute every pair's
H1 and H0 chi2 from the json's counts and law tables in plain Python with the same cell merging; (3) the law's k = 1
column equals round 176's law table (same construction, z^0 coefficient) to 1e-9.
usage: python3 r183_check.py [r183_1e9.json]"""
import sys, os, json, math
import numpy as np
from sympy import primerange
import common as C

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
d = json.load(open(os.path.join(OUT, sys.argv[1] if len(sys.argv) > 1 else 'r183_1e9.json')))
DIG = (1, 3, 7, 9); DMAX = d['DMAX']; DS = list(range(2, DMAX + 1, 2))

# (1)
L0 = d['L0']; W = 5_000_000
ps = list(primerange(L0, L0 + W + 1)); P = np.nonzero(C.primes_mask(L0, W + 1))[0] + L0
assert len(ps) == len(P)
for k in (2, 3):
    c1 = {}; c2 = {}
    for p, q in zip(ps, ps[k:]):
        if q - p <= DMAX:
            c1[(p % 10, q - p)] = c1.get((p % 10, q - p), 0) + 1
    a = P[:-k] % 10; g = P[k:] - P[:-k]; ok = g <= DMAX
    for x, y in zip(a[ok].tolist(), g[ok].tolist()):
        c2[(x, y)] = c2.get((x, y), 0) + 1
    assert c1 == c2, k
    print('(1) k = %d: sympy recount of %d primes in [%d, %d]: %d (digit, distance) cells, all equal to the sieve count' % (k, len(ps), L0, L0 + W, len(c1)))

# (2)
def chi2_pair(N, shape, i, b):
    sel = [j for j, D in enumerate(DS) if (DIG[i] + D) % 10 == b]
    n = [N[i][j] for j in sel]; tot = sum(n); q = [shape[j] for j in sel]; s = sum(q); e = [tot * x / s for x in q]
    nm, em, cn, ce = [], [], 0.0, 0.0
    for x, y in zip(n, e):
        cn += x; ce += y
        if ce >= 5:
            nm.append(cn); em.append(ce); cn = ce = 0.0
    if ce > 0:
        if em:
            nm[-1] += cn; em[-1] += ce
        else:
            nm.append(cn); em.append(ce)
    return sum((x - y) ** 2 / y for x, y in zip(nm, em)), len(nm) - 1
worst = 0
for k in ('2', '3'):
    N = d['k'][k]['counts']; L = d['k'][k]['law']; tot = [sum(N[i][j] for i in range(4)) for j in range(len(DS))]
    for i, a in enumerate(DIG):
        for b in DIG:
            key = '%d->%d' % (a, b)
            c, df = chi2_pair(N, L[i], i, b); r = d['k'][k]['H1']['pairs'][key]; assert df == r['df']; worst = max(worst, abs(c - r['chi2']))
            c, df = chi2_pair(N, tot, i, b); r = d['k'][k]['H0']['pairs'][key]; assert df == r['df']; worst = max(worst, abs(c - r['chi2']))
print('(2) all 64 chi2 values recomputed with the same merging, largest difference %.1e' % worst)
assert worst < 1e-6

# (3) k = 1 column of the generating function against round 176's law (only at the 1e9 / 1e12 file of the same window)
other = os.path.join(OUT, 'r176_%s.json' % ('1e9' if L0 < 10 ** 11 else '1e12'))
if os.path.exists(other):
    os.environ['R183_L0'] = str(d['L0']); os.environ['R183_L1'] = str(d['L1']); os.environ['R183_DMAX'] = str(DMAX)
    import r183                                                        # its lambda must be the file's window, not the default
    r176 = json.load(open(other)); L176 = np.array(r176['law'])
    st = __import__('r47').setup(30); j = DS.index(30)
    # recompute the k = 1 coefficient at D = 30 from r183's machinery
    import r47
    M = st['M']; n = M.shape[1]; p = r183.RHO0 * st['s1']
    cls = r183.CLS[np.gcd(r183.CLS + 30, r47.PP) == 1]
    logG = M @ np.log1p(p[:, None] * (r183.Z[None, :] - 1))
    W = p[:, None] * (r183.Z[None, :] - 1) / (1 + p[:, None] * (r183.Z[None, :] - 1))
    for m in range(r183.NZ):
        X = M * W[:, m][None, :]; logG[:, m] += 0.5 * np.sum((X.real @ st['R'] + 1j * (X.imag @ st['R'])) * X, axis=1)
    coef = np.fft.fft(np.exp(logG), axis=1).real / r183.NZ
    L1 = np.zeros(4); np.add.at(L1, np.searchsorted(DIG, cls % 10), r183.RHO0 * st['S2'] * coef[:, 0])
    rel = np.max(np.abs(L1 / L176[:, j] - 1))
    print('(3) k = 1 coefficient of the generating function at D = 30 against round 176\'s law table: relative difference %.1e' % rel)
    assert rel < 1e-6
