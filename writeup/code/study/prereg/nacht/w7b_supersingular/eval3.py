import sys, json
sys.dont_write_bytecode = True
from collections import defaultdict
from pgl import stabilizer
for f in ('ratios_7_8.jsonl', 'ratios_9.jsonl'):
    R = [json.loads(l) for l in open(f)]
    by = defaultdict(lambda: defaultdict(lambda: [0, 0, set()]))
    for r in R:
        x = by[r['M']][r['n']]
        x[0] += 1
        x[1] += len(r['torsion_pairs']) > 0
        x[2] |= set(r['torsion_pairs'])
    print('==', f, 'primes', len(by), 'chars', len(R))
    for M in sorted(by):
        st = stabilizer(M)
        hits = {n: (v[1], v[0], sorted(v[2])) for n, v in by[M].items() if v[1]}
        has = bool(hits)
        print(M, 'deg', R[[r['M'] for r in R].index(M)]['D'], 'stab', st, 'pairs' if has else 'none', hits)
