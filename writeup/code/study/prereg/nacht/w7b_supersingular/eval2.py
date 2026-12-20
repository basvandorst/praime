import sys, json, math
sys.dont_write_bytecode = True
from fractions import Fraction
from collections import Counter, defaultdict
from eng import deg, pmod, irreducible
from asrule import predict
def s2(a):
    return bin(a).count('1')
print('== D1')
c = defaultdict(lambda: [0, 0, 0, []])
for l in open('as_17_21.jsonl'):
    r = json.loads(l)
    ss = all(s == '1/2' for s in r['slopes'])
    p = predict(r['j'], r['f_exponents'])
    c[r['j']][0] += 1; c[r['j']][1] += ss; c[r['j']][2] += (ss == p)
    if ss:
        c[r['j']][3].append(r['f_exponents'])
for j in sorted(c):
    print('j', j, 'curves', c[j][0], 'ss', c[j][1], 'rule correct', c[j][2], 'ss sets', c[j][3][:20])
T = [json.loads(l) for l in open('test_9.jsonl')]
print('== D2/D3 degree 9 chars', len(T), 'NP len ok', all(len(r['slopes']) == r['D'] - 2 for r in T))
prime = [r for r in T if len(r['fac']) == 1 and list(r['fac'].values())[0] == 1]
by = defaultdict(list)
for r in prime:
    by[(r['M'], r['n'])].append(r)
a_ok = sum(1 for r in prime if all(s in ('0', '1') for s in r['slopes']))
b_ok = 0; bad = []
for (M, n), rs in by.items():
    d = rs[0]['D']; q = (1 << d) - 1
    y = {r['ch'][0]: (r['slopes'].count('1') if all(s in ('0', '1') for s in r['slopes']) else None) for r in rs}
    if any(u for u in range(1, q) if math.gcd(u, q) == 1 and all(y[j] == s2(u * j % q) - 1 for j in y)):
        b_ok += 1
    else:
        bad.append((M, n))
print('D2 prime moduli', len({r['M'] for r in prime}), 'chars', len(prime), 'slopes in {0,1}', a_ok, 'classes', len(by), 'u found', b_ok, bad[:5])
g = [r for r in T if 'glued' in r]
gok = sum(1 for r in g if sorted(map(Fraction, r['glued'])) == sorted(map(Fraction, r['slopes'])))
print('D3 composite moduli', len({r['M'] for r in g}), 'chars r>=2', len(g), 'glue match', gok)
for r in [r for r in g if sorted(map(Fraction, r['glued'])) != sorted(map(Fraction, r['slopes']))][:5]:
    print('   miss', r['M'], r['fac'], r['n'], r['slopes'], r['glued'])
others = [r for r in T if 'glued' not in r and r not in prime]
print('   prime-power conductors in sample (no claim):', Counter((r['M'], ' '.join(r['slopes'])) for r in others).most_common(5))
print('== D4')
out = open('eval1_out.txt').read()
line = [l for l in out.splitlines() if l.startswith('C2 degree 9-10')][0]
cand = [int(x) for x in line.split(':')[1].strip(' []').split(',')]
print('candidates', len(cand), 'reducible among them', [M for M in cand if not irreducible(M)])
print('ss chars at degree 9 sample', sum(1 for r in T if r['slopes'] and all(s == '1/2' for s in r['slopes'])))
print('== D5')
T10 = [json.loads(l) for l in open('test_10.jsonl')]
grp = defaultdict(list)
for r in T10:
    if r['n'] % 2 == 0 and r['n'] & (r['n'] - 1):
        grp[(r['M'], r['n'])].append(r)
def pred(d, a):
    s = s2(a)
    return tuple(sorted([Fraction(s, d)] * d + [Fraction(1)] * (d - 1 - s) + [Fraction(0)] * (s - 1)))
for (M, n), rs in sorted(grp.items()):
    d = 5; q = 31; n1 = n
    while n1 % 2 == 0:
        n1 //= 2
    obs = Counter(tuple(sorted(Fraction(s) for s in r['slopes'])) for r in rs)
    pa = [a for a in range(1, q) if q // math.gcd(a, q) == n1]
    pr = Counter()
    for a in pa:
        pr[pred(d, a)] += len(rs) // len(pa)
    print('M', M, 'n', n, 'chars', len(rs), 'match', obs == pr)
    if obs != pr:
        print('  obs', {' '.join(map(str, k)): v for k, v in obs.items()})
        print('  pred', {' '.join(map(str, k)): v for k, v in pr.items()})
print('  pure-wild P^2 d=5 slopes:', Counter(' '.join(r['slopes']) for r in T10 if r['n'] & (r['n'] - 1) == 0))
print('== D6')
for l in open('covers_t9_t10.jsonl'):
    r = json.loads(l)
    if r['cover_ss'] and r['genus'] > 0:
        print('  ss cover', r['M'], 'n', r['n'], 'genus', r['genus'], 'ch', r['ch'])
print('  total covers', sum(1 for _ in open('covers_t9_t10.jsonl')))
