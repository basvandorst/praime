import sys, json, math
sys.dont_write_bytecode = True
from fractions import Fraction
from collections import Counter, defaultdict
from eng import deg
recs = [json.loads(l) for l in open(sys.argv[1])]
def s2(a):
    return bin(a).count('1')
def predict(d, a):
    s = s2(a)
    return sorted([Fraction(s, d)] * d + [Fraction(1)] * (d - 1 - s) + [Fraction(0)] * (s - 1))
groups = defaultdict(list)
for r in recs:
    if len(r['fac']) != 1:
        continue
    (P, k), = r['fac'].items()
    d = deg(int(P))
    if k != 2 or d < 2 or r['n'] % 2 or r['n'] == 2 or r['n'] & (r['n'] - 1) == 0:
        continue
    groups[(r['M'], r['n'])].append(r)
ok = 0
for (M, n), rs in sorted(groups.items()):
    d = deg(M) // 2
    q = (1 << d) - 1
    n1 = n
    while n1 % 2 == 0:
        n1 //= 2
    obs = Counter(tuple(sorted(Fraction(s) for s in r['slopes'])) for r in rs)
    pa = [a for a in range(1, q) if q // math.gcd(a, q) == n1]
    pred = Counter()
    for a in pa:
        pred[tuple(predict(d, a))] += len(rs) // len(pa)
    good = obs == pred and len(rs) % len(pa) == 0
    ok += good
    if not good:
        print('MISMATCH', M, n, dict(obs), dict(pred))
print('P^2 mixed classes', len(groups), 'match', ok)
