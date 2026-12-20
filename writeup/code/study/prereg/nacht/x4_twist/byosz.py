import sys
from collections import defaultdict
from tp import *
from census import conditions
for fn in sys.argv[1:]:
    obs = defaultdict(int); pr = defaultdict(float); cnt = defaultdict(int); Ps=set(); failP=defaultdict(set)
    for q, d, P, j, osz, even, vals in rows(fn):
        p, r = params(q)
        deg, h = hodge(q, d, j)
        c = conditions(q, d, j)
        key = (osz, c, selfdual(q,d,j))
        cnt[key] += 1
        pr[key] += 1 - (1 - p ** (-osz)) ** c
        ok = all(vals[x] == tp_p(x, h) for x in vertices(q, d, j))
        if not ok:
            obs[key] += 1; failP[key].add(P)
        Ps.add(P)
    print(fn.split('/')[-1], 'P', len(Ps))
    for key in sorted(cnt):
        if obs[key] or pr[key] > 0.5:
            print('  osz,c,sd', key, 'pairs', cnt[key], 'obs', obs[key], 'pred %.1f' % pr[key], 'distinctP', len(failP[key]))
