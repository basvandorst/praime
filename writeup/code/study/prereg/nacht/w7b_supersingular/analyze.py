import sys, json, math
sys.dont_write_bytecode = True
from fractions import Fraction
from collections import defaultdict, Counter
from eng import pmod, deg
recs = [json.loads(l) for l in open(sys.argv[1])]
half = '1/2'
bad_len = sum(1 for r in recs if len(r['slopes']) != r['D'] - 2)
print('primitive chars', len(recs), 'NP length != D-2:', bad_len)
orb = defaultdict(list)
for r in recs:
    key = (r['M'], r['n'], tuple(sorted({tuple((c * b) % o for c, o in zip(r['ch'], [1]*len(r['ch'])))
                                           for b in [1]})))
for r in recs:
    orb[(r['M'], r['n'])].append(r)
agree = disagree = 0
per_char_ss = Counter()
for r in recs:
    ss = all(s == half for s in r['slopes'])
    per_char_ss[ss] += 1
if 'tors' in recs[0]:
    for key, rs in orb.items():
        pass
by_M = defaultdict(list)
for r in recs:
    by_M[r['M']].append(r)
mismatch = []
for M, rs in by_M.items():
    np_ss_all = all(all(s == half for s in r['slopes']) for r in rs)
    if 'tors' in rs[0]:
        num_all = all(all(t > 0 for t in r['tors']) for r in rs)
        if np_ss_all != num_all:
            mismatch.append(M)
print('moduli', len(by_M), 'NP-vs-numeric all-torsion mismatches (primitive level):', mismatch)
ch_mis = 0
for M, rs in by_M.items():
    for n in {r['n'] for r in rs}:
        grp = [r for r in rs if r['n'] == n]
        npss = all(all(s == half for s in r['slopes']) for r in grp)
        if 'tors' in grp[0]:
            nt = all(all(t > 0 for t in r['tors']) for r in grp)
            ch_mis += (npss != nt)
print('per (modulus, order) class mismatches:', ch_mis)
def divisors_ok(M, ssprim, allM):
    for d in allM:
        if deg(d) >= 1 and pmod(M, d) == 0 and not ssprim.get(d, True):
            return False
    return True
ssprim = {M: all(all(s == half for s in r['slopes']) for r in rs) for M, rs in by_M.items()}
nonvac = {M: any(len(r['slopes']) > 0 for r in rs) for M, rs in by_M.items()}
Dmax = max(r['D'] for r in recs)
allss = []
for M in range(4, 2 << Dmax):
    if divisors_ok(M, ssprim, list(by_M)):
        hasz = any(nonvac.get(d, False) for d in by_M if pmod(M, d) == 0)
        if hasz:
            allss.append(M)
print('all-torsion (supersingular full ray class) moduli with zeros:', [(M, bin(M)[2:]) for M in allss])
print('primitive-supersingular conductors:', [(M, bin(M)[2:]) for M in sorted(by_M) if ssprim[M] and nonvac[M]])
