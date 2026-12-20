from lib import *
import cmath
from collections import Counter
for n in range(8, 23):
    M = mu(n); top = 1 << n
    cw = Counter(); cb = Counter(); cwb = Counter()
    for i, m in enumerate(M):
        if m:
            x = i | top
            w = wt(x); b = b11(x)
            cw[w] += m; cb[b & 1] += m; cwb[(w & 3, b & 1)] += m
    s = 2 ** (n / 2)
    out = []
    for mm in (3, 4, 5, 6):
        z = sum(v * cmath.exp(2j * cmath.pi * w / mm) for w, v in cw.items())
        out.append("w%d:%.2f" % (mm, abs(z) / s))
    rs = cb[0] - cb[1]
    out.append("RS:%.3f" % (rs / s))
    out.append("RS/2^n:%.4f" % (rs / top))
    print(n, " ".join(out), dict(cwb))
