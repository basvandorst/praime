import sys
import sigpred
def irr_file(d):
    return [int(x) for x in open(f'data/irr_{d}.txt')]
sigpred.irreducibles = irr_file
from pf import factor, deg, ps
from collections import Counter
for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1):
    s = sigpred.predict(n)
    if s == 0:
        print(n, 'ZERO', flush=True); continue
    c = Counter(factor(s))
    print(n, 'maxdeg', max(deg(q) for q in c), ' * '.join('(%s)^%d' % (ps(q), e) for q, e in sorted(c.items())), flush=True)
