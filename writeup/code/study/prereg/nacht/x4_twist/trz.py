import sys
from collections import defaultdict
from tp import *
for fn in sys.argv[1:]:
    fails = defaultdict(int); allP = set()
    for q, d, P, j, osz, even, vals in rows(fn):
        deg, h = hodge(q, d, j)
        allP.add(P)
        if not all(vals[x] == tp_p(x, h) for x in vertices(q, d, j)):
            fails[P] += 1
    top = lambda P: (P // q ** (d - 1)) % q
    tz = [P for P in allP if top(P) == 0]
    print(fn, 'P', len(allP), 'trace0', len(tz), 'trace0 failing', sum(1 for P in tz if fails[P]), 'nonzero-trace failing', sum(1 for P in allP if top(P) and fails[P]), 'mean fails trace0', sum(fails[P] for P in tz) / max(1, len(tz)), 'nonzero', sum(fails[P] for P in allP if top(P)) / max(1, len(allP) - len(tz)))
