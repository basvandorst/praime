import sys, json, math
sys.dont_write_bytecode = True
from fractions import Fraction
from collections import Counter, defaultdict
from eng import deg, pmod
half = '1/2'
train = [json.loads(l) for l in open('train2_2_6.jsonl')]
test = [json.loads(l) for l in open(sys.argv[1])]
covers = [json.loads(l) for l in open(sys.argv[2])]
asr = [json.loads(l) for l in open(sys.argv[3])]
def s2(a):
    return bin(a).count('1')
print('test primitive chars', len(test), 'degrees', sorted(Counter(r['D'] for r in test).items()))
print('NP length != D-2:', sum(1 for r in test if len(r['slopes']) != r['D'] - 2))
cls = defaultdict(list)
for r in test:
    cls[(r['M'], r['n'])].append(r)
mis = []
for k, rs in cls.items():
    npss = all(all(s == half for s in r['slopes']) for r in rs)
    nt = all(all(t > 0 for t in r['tors']) for r in rs)
    if npss != nt:
        mis.append(k)
print('C1 classes', len(cls), 'mismatches', len(mis), mis[:10])
partial_num = sum(1 for r in test if 0 < sum(1 for t in r['tors'] if t > 0) < len(r['tors']))
print('C1 extra: chars with some but not all zeros numerically torsion:', partial_num)
allr = train + test
ssprim = defaultdict(lambda: True)
nonvac = defaultdict(bool)
for r in allr:
    if any(s != half for s in r['slopes']):
        ssprim[r['M']] = False
    if r['slopes']:
        nonvac[r['M']] = True
conds = sorted({r['M'] for r in allr})
alltors = []
for M in range(4, 1 << 9):
    dv = [c for c in conds if pmod(M, c) == 0]
    if all(ssprim[c] for c in dv) and any(nonvac[c] for c in dv):
        alltors.append(M)
print('C2 all-torsion moduli deg<=8:', [(M, bin(M)[2:]) for M in alltors])
ssall = set(M for M in range(2, 1 << 9) if all(ssprim[c] for c in conds if pmod(M, c) == 0))
cand = []
for M in range(1 << 9, 1 << 11):
    props = [c for c in range(2, M) if deg(c) >= 1 and pmod(M, c) == 0]
    if all(c in ssall for c in props):
        cand.append(M)
print('C2 degree 9-10 moduli all of whose proper divisors are all-torsion-or-vacuous (need own check):', cand)
prime = [r for r in test if len(r['fac']) == 1 and list(r['fac'].values())[0] == 1]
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
print('C3 prime chars', len(prime), '(a) slopes in {0,1}:', a_ok, '| (P,n) classes', len(by), '(b) pass', b_ok, 'fail', bad[:10])
g = [r for r in test if 'glued' in r]
gok = sum(1 for r in g if sorted(map(Fraction, r['glued'])) == sorted(map(Fraction, r['slopes'])))
print('C4 chars with r>=2', len(g), 'glue match', gok)
gbad = [r for r in g if sorted(map(Fraction, r['glued'])) != sorted(map(Fraction, r['slopes']))]
for r in gbad[:5]:
    print('   C4 miss', r['M'], r['fac'], r['n'], r['slopes'], r['glued'])
ssc = [r for r in test if all(s == half for s in r['slopes']) and r['slopes']]
print('C4b ss chars', len(ssc), 'with >1 prime factor:', sum(1 for r in ssc if len(r['fac']) > 1))
print('   ss char conductor/order types:', sorted(Counter((tuple(sorted((deg(int(P)), a) for P, a in r['fac'].items())), r['n']) for r in ssc).items()))
ssv = [c for c in covers if c['cover_ss'] and c['genus'] > 0]
exc = []
for c in ssv:
    n = c['n']
    if n & (n - 1) or c['M'] not in (1 << c['D'], (1 << c['D']) | 1 if False else None) and not is_tk(c['M']) if False else False:
        pass
def tk(M):
    D = deg(M)
    t1 = 1
    for _ in range(D):
        t1 = (t1 << 1) ^ t1
    return M == 1 << D or M == t1
exc = [c for c in ssv if (c['n'] & (c['n'] - 1)) or not tk(c['M'])]
print('C5 cyclic covers', len(covers), 'ss covers genus>0', len(ssv), 'exceptions', len(exc), [(c['M'], c['n']) for c in exc][:10])
print('   ss covers:', sorted(Counter((c['M'], c['n'], c['genus']) for c in ssv).items()))
def c6pred(exps):
    return all(e == 1 or (e - 1) & (e - 2) == 0 for e in exps)
c6 = defaultdict(lambda: [0, 0, 0])
for r in asr:
    ss = all(s == half for s in r['slopes'])
    p = c6pred(r['f_exponents'])
    c6[r['j']][0] += 1
    c6[r['j']][1] += ss
    c6[r['j']][2] += (ss == p)
for j in sorted(c6):
    print('C6 j', j, 'curves', c6[j][0], 'ss', c6[j][1], 'prediction correct', c6[j][2])
for r in asr:
    ss = all(s == half for s in r['slopes'])
    if ss != c6pred(r['f_exponents']):
        print('   C6 miss', r['j'], r['f_exponents'], r['slopes'])
