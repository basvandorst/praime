from lib import *
from lib2 import *
import random
from statistics import correlation, mean, pvariance
random.seed(1)
for n in (16, 18, 20, 21, 22):
    L = irr(n)
    sample = random.sample(list(L), min(len(L), 40000))
    a = [wt(f) for f in sample]; b = [wt(shift1(f)) for f in sample]
    S = []
    while len(S) < 40000:
        f = random.getrandbits(n - 1) << 1 | 1 | (1 << n)
        if wt(f) & 1: S.append(f)
    c = [wt(f) for f in S]; d = [wt(shift1(f)) for f in S]
    print(n, "irr corr(w, w(f(t+1))) %.4f" % correlation(a, b), " S %.4f" % correlation(c, d),
          " var w irr %.3f S %.3f" % (pvariance(a), pvariance(c)))
