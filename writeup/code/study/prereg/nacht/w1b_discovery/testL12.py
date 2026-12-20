from sigpred import predict
from pf import factor, deg, ps
from collections import Counter
for line in open('test_sigma.txt'):
    n, I, s = map(int, line.split())
    p = predict(n)
    fac = Counter(factor(s)) if s else {}
    md = max((deg(f) for f in fac), default=0)
    print('n', n, 'L1', p == s, 'sigma!=0', s != 0, 'maxfactordeg', md, 'L2', s != 0 and md <= 4,
          ' * '.join('(%s)^%d' % (ps(q), e) for q, e in sorted(fac.items())))
