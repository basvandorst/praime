import json, sys, math
sys.dont_write_bytecode = True
from collections import defaultdict, Counter
R = [json.loads(l) for l in open(sys.argv[1])]
idx = {}
for r in R:
    idx[(r['M'], tuple(r['ch']))] = r
ords = {}
viol = eq = less = tot = 0
for r in R:
    T = sum(1 for x in r['tors'] if x > 0)
    if T == 0:
        continue
    tot += 1
    n = r['n']
    M = r['M']
    mins = None
    conj = [k for (MM, ch), k in idx.items() if MM == M and k['n'] == n]
    base = r['ch']
    halves = []
    for k in conj:
        halves.append(k['slopes'].count('1/2'))
    hmin = min(halves)
    if T > hmin:
        viol += 1
    elif T == hmin:
        eq += 1
    else:
        less += 1
print('chars with torsion zeros', tot, 'T > min#half over class', viol, 'T == min', eq, 'T < min', less)
