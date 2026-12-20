from lib import *
import cmath
from collections import Counter
W = {}
for n in range(6, 25):
    W[n] = Counter(wt(x) for x in irr(n))
import json
json.dump({n: dict(c) for n, c in W.items()}, open("wtab_train.json", "w"))
for m in (3, 4, 5, 6, 8, 12):
    print("m =", m)
    for n in range(8, 25):
        N = sum(W[n].values()); P = base_w(n)
        z = sum(v * cmath.exp(2j * cmath.pi * w / m) for w, v in W[n].items())
        b = N * sum(p * cmath.exp(2j * cmath.pi * w / m) for w, p in P.items())
        s = 2 ** (n / 2) / n
        d = (z - b) / s
        print("  %2d  irr %9.2f%+9.2fi  base %9.2f%+9.2fi  dev/s %7.3f%+7.3fi |%.3f|" % (n, z.real, z.imag, b.real, b.imag, d.real, d.imag, abs(d)))
