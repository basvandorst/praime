#!/usr/bin/env python3
# Referee check of Lemma Q (h158): for every set of distinct periods with sum <= SMAX,
# is the W-step (1 on [1,W], 0 on [W+1,2W]) representable as a sum of d_j-periodic functions?
# Over Q: exact rank test (sympy-free, Fractions). Over F2: bit-vector elimination.
# Reports: failures of the lemma at W0 = 1 + sum(d) (should be none) and the true thresholds.
import sys, json, itertools
from fractions import Fraction

SMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 20

def distinct_sets(smax):
    out = []
    def rec(start, remaining, cur):
        if cur: out.append(tuple(cur))
        for d in range(start, remaining + 1):
            rec(d + 1, remaining - d, cur + [d])
    rec(1, smax, [])
    return out

def columns(periods, W):
    # unknowns: for each period d, d values p_d(r), r in 0..d-1 ; equations n = 1..2W
    cols = []
    for d in periods:
        for r in range(d):
            cols.append([1 if (n % d) == r else 0 for n in range(1, 2 * W + 1)])
    return cols

def in_span_Q(cols, target):
    # Gaussian elimination on the augmented system A x = target, A columns = cols
    m = len(target); k = len(cols)
    rows = [[Fraction(cols[j][i]) for j in range(k)] + [Fraction(target[i])] for i in range(m)]
    rk = 0
    for c in range(k):
        piv = next((i for i in range(rk, m) if rows[i][c] != 0), None)
        if piv is None: continue
        rows[rk], rows[piv] = rows[piv], rows[rk]
        pv = rows[rk][c]; rows[rk] = [v / pv for v in rows[rk]]
        for i in range(m):
            if i != rk and rows[i][c] != 0:
                f = rows[i][c]; rows[i] = [a - f * b for a, b in zip(rows[i], rows[rk])]
        rk += 1
    # inconsistent iff some row is all zero in A-part but nonzero in target
    for r in rows:
        if all(v == 0 for v in r[:k]) and r[k] != 0:
            return False
    return True

def in_span_F2(cols, target):
    m = len(target)
    def tobits(v): return int(''.join('1' if x & 1 else '0' for x in v), 2)
    basis = []
    def reduce(x):
        for b in basis: x = min(x, x ^ b)
        return x
    for c in cols:
        x = reduce(tobits(c))
        if x: basis.append(x); basis.sort(reverse=True)
    return reduce(tobits(target)) == 0

def threshold(periods, field):
    # minimal W such that the step is NOT representable, searched up to 1+sum+2
    W0 = 1 + sum(periods)
    res = {}
    for W in range(1, W0 + 3):
        target = [1] * W + [0] * W
        cols = columns(periods, W)
        rep = in_span_Q(cols, target) if field == 'Q' else in_span_F2(cols, target)
        res[W] = rep
    # lemma: at W0 not representable; also monotone? report first W with not representable and whether it stays
    first = next((W for W in range(1, W0 + 3) if not res[W]), None)
    return res, first

sets = distinct_sets(SMAX)
out = {'SMAX': SMAX, 'nsets': len(sets), 'failures': [], 'thresholds': {}}
maxratio = 0
for P in sets:
    W0 = 1 + sum(P)
    rec = {}
    for field in ('Q', 'F2'):
        res, first = threshold(P, field)
        if res[W0]:
            out['failures'].append({'periods': P, 'field': field, 'W0': W0})
        # non-monotone check: representable again after first non-representable?
        nonmono = any(res[W] for W in range(first, W0 + 3)) if first else None
        rec[field] = {'first_impossible_W': first, 'W0': W0, 'nonmonotone': nonmono}
    out['thresholds'][str(P)] = rec
    if rec['Q']['first_impossible_W']:
        maxratio = max(maxratio, rec['Q']['first_impossible_W'] / W0)
out['max_threshold_over_W0_Q'] = maxratio
# a few named examples
for P in [(1, 2, 3), (2, 3, 4, 5, 6), (3, 4, 5, 6, 7), (1,), (2,), (5, 7)]:
    if str(P) in out['thresholds']:
        print(P, out['thresholds'][str(P)])
print('sets', len(sets), 'failures', len(out['failures']), 'max threshold/W0 over Q', maxratio)
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH160/lemmaQ_ref.json', 'w'), indent=1, default=str)
