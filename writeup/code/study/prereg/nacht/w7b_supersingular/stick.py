import sys, json, math
sys.dont_write_bytecode = True
from collections import defaultdict
recs = [json.loads(l) for l in open(sys.argv[1])]
def s2(a):
    return bin(a).count('1')
prime = [r for r in recs if len(r['fac']) == 1 and list(r['fac'].values())[0] == 1 and r['D'] >= 3]
by = defaultdict(list)
for r in prime:
    by[(r['M'], r['n'])].append(r)
tot = ok01 = 0
good = 0
bad = []
for (M, n), rs in sorted(by.items()):
    d = rs[0]['D']; q = (1 << d) - 1
    y = {}
    for r in rs:
        tot += 1
        sl = r['slopes']
        is01 = all(s in ('0', '1') for s in sl)
        ok01 += is01
        y[r['ch'][0]] = sl.count('1') if is01 else None
    us = [u for u in range(1, q) if math.gcd(u, q) == 1 and all(y[j] == s2(u * j % q) - 1 for j in y)]
    if us:
        good += 1
    else:
        bad.append((M, d, n))
print('prime-modulus primitive chars', tot, 'NP slopes all in {0,1}:', ok01)
print('(prime, order) classes', len(by), 'with unit u: #slope1(chi_j) = s(u j mod 2^d-1) - 1 for all j:', good, 'failures', bad[:20])
