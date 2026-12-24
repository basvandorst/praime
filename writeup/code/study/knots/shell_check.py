import math, numpy as np; from kern_p0 import build_p0; from sympy import primerange
p0 = 3; K = build_p0(4, p0); P = 1999; M = P ** 1.6
pr = [p for p in primerange(3, 2000) if p != p0]
for lo, hi in ((0, 400), (400, 800), (800, 1200), (1200, 2000)):
    tot1 = 0.0; tot3 = 0.0; n = 0; ks = 0.0
    for i, p in enumerate(pr):
        for q in pr[i + 1:]:
            if not (lo < max(p, q) <= hi): continue
            D = p0 * p * q; J = math.sqrt(D / M); n += 1
            if D % 4 == 1: kk = K['Ks'](J)[0]; e1 = e3 = -kk / math.sqrt(D)
            else: e1 = -(K['Km'](J)[0] + K['Ko'](J)[0]) / math.sqrt(D); e3 = -(K['Km'](J)[0] - K['Ko'](J)[0]) / math.sqrt(D)
            tot1 += 4 * e1; tot3 += 4 * e3
    print('shell max(p,q) in (%d, %d]: %d unordered pairs; predicted shell contribution to DeltaVar: class 1 %+.2f, class 3 %+.2f; mean E per pair class 1 %+.3e' % (lo, hi, n, tot1, tot3, tot1 / 4 / n), flush=True)
