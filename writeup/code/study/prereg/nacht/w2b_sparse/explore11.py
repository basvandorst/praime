import model
from model import *
rows = load('tri_train.txt')
N = 300
allinfo = list(model._info)
for dmax in (4, 6, 8, 10):
    model._info = [x for x in allinfo if x[0] <= dmax]
    out = []
    for lo, hi in ((20, 100), (101, 200), (201, 300)):
        t = 0; e = 0.0
        for n in range(lo, hi + 1):
            for k in range(1, n):
                if math.gcd(n, k) != 1: continue
                t += rows[(n, k)][0] == 1; e += EC(n, k, None)
        out.append('%d-%d: %d/%.1f=%.3f' % (lo, hi, t, e, t / e))
    print(dmax, ' '.join(out))
