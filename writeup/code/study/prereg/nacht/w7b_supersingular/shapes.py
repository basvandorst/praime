import sys, json
sys.dont_write_bytecode = True
from collections import defaultdict, Counter
from eng import deg
recs = [json.loads(l) for l in open(sys.argv[1])]
g = defaultdict(Counter)
for r in recs:
    shape = tuple(sorted((deg(int(P)), a) for P, a in r['fac'].items()))
    n = r['n']; two = n & -n
    g[(shape, 'odd' if two == 1 else ('2pow' if two == n else 'mixed'))][' '.join(r['slopes'])] += 1
for k in sorted(g):
    print(k, dict(g[k].most_common(6)))
