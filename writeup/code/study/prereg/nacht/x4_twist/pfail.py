import sys
from collections import defaultdict
from tp import *
fn = sys.argv[1]
cnt = defaultdict(int); js = defaultdict(list); allP = set()
for q, d, P, j, osz, even, vals in rows(fn):
    p, r = params(q)
    allP.add(P)
    deg, h = hodge(q, d, j)
    if osz != r * d:
        continue
    if not all(vals[x] == tp_p(x, h) for x in vertices(q, d, j)):
        cnt[P] += 1; js[P].append(j)
dig = lambda P: [(P // q ** i) % q for i in range(d)]
print(fn.split('/')[-1], 'P total', len(allP), 'failing', len(cnt))
for P in sorted(cnt, key=lambda x: -cnt[x])[:40]:
    print(P, dig(P), cnt[P], sorted(js[P])[:8])
