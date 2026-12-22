"""Independent check of round 176: (1) recount the gaps per last digit in [1e9, 1e9 + 5e6) with sympy.primerange and
plain integers and compare with the counts of r176_1e9.json restricted the same way (recomputed here with
common.primes_mask on that sub-window, so the comparison is sieve vs sympy); (2) recompute every pair's chi2 for H1
and H0 from the json's counts and law table in plain Python; (3) print the cells that drive the H0 failure and the
mod-5 reading: for a pair a -> b the interior offsets i with a + i = 0 mod 5 can never be prime, so the gap D is
helped or hindered by the class a, which is the 'own cadence' of the loop.
usage: python3 r176_check.py [r176_1e9.json]"""
import sys, os, json, math
from sympy import primerange
import numpy as np
import common as C

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
d = json.load(open(os.path.join(OUT, sys.argv[1] if len(sys.argv) > 1 else 'r176_1e9.json')))
DIG = (1, 3, 7, 9); DS = d['D']; DMAX = d['DMAX']
N = np.array(d['counts']); L = np.array(d['law'])

# (1) sympy recount on a sub-window
L0 = d['L0']; W = 5_000_000
ps = list(primerange(L0, L0 + W + 1))
cnt = {}
for p, q in zip(ps, ps[1:]):
    g = q - p
    if g <= DMAX:
        cnt[(p % 10, g)] = cnt.get((p % 10, g), 0) + 1
P = np.nonzero(C.primes_mask(L0, W + 1))[0] + L0
a = P[:-1] % 10; g = np.diff(P)
ok = g <= DMAX
cnt2 = {}
for x, y in zip(a[ok].tolist(), g[ok].tolist()):
    cnt2[(x, y)] = cnt2.get((x, y), 0) + 1
assert cnt == cnt2, 'sympy recount differs from the sieve count'
print('(1) sympy recount of %d primes in [%d, %d]: %d (digit, gap) cells, all equal to the sieve count' % (len(ps), L0, L0 + W, len(cnt)))

# (2) chi2 per pair in plain Python
def chi2_pair(i, b, shape):
    sel = [j for j, D in enumerate(DS) if (DIG[i] + D) % 10 == b]
    n = [N[i, j] for j in sel]; tot = sum(n)
    q = [shape[j] for j in sel]; s = sum(q); q = [x / s for x in q]
    chi = sum((n[k] - tot * q[k]) ** 2 / (tot * q[k]) for k in range(len(sel)) if q[k] > 0)
    df = sum(1 for x in q if x > 0) - 1
    return chi, df

tot_shape = N.sum(0)
worst = 0
for i, a_ in enumerate(DIG):
    for b in DIG:
        key = '%d->%d' % (a_, b)
        c1, df1 = chi2_pair(i, b, L[i]); c0, df0 = chi2_pair(i, b, tot_shape)
        r1 = d['H1_hardy_littlewood']['pairs'][key]; r0 = d['H0_pair_blind']['pairs'][key]
        worst = max(worst, abs(c1 - r1['chi2']), abs(c0 - r0['chi2']))
        assert df1 == r1['df'] and df0 == r0['df']
print('(2) all 32 chi2 values recomputed, largest difference from the json %.2e' % worst)
assert worst < 1e-6

# (3) the mechanism: the cells with the largest H0 deviation, and the mod-5 reading
rows = []
for i, a_ in enumerate(DIG):
    for j, D in enumerate(DS):
        T = tot_shape[j]; b = (a_ + D) % 10
        if T == 0 or b not in DIG:
            continue
        sel = [k for k, D2 in enumerate(DS) if (a_ + D2) % 10 == b]
        e = T * N[i, sel].sum() / tot_shape[sel].sum()             # pair-blind expectation of the cell within its pair
        rows.append((abs(N[i, j] - e) / math.sqrt(e), a_, D, N[i, j] / e, N[i, j]))
rows.sort(reverse=True)
print('(3) cells with the largest deviation from pair-blind, z = (n - e)/sqrt(e), ratio n/e:')
for z, a_, D, r, n in rows[:12]:
    killed = sorted(i for i in range(2, D, 2) if (a_ + i) % 5 == 0)
    print('   a = %d, D = %3d: z %6.1f ratio %.3f (n = %d); interior offsets killed by 5: %s' % (a_, D, z, r, int(n), killed))
print('    (an offset i with a + i = 0 mod 5 cannot be prime, so it does not compete with the gap D; a gap whose')
print('     interior is sparser in rough points for class a is more frequent after a prime of that class. The sign')
print('     of z is relative to the other gaps of the same pair: D = 4 after a 3 loses because 14, 24, ... gain more)')
