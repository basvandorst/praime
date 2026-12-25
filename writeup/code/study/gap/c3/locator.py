# Count-bisection locator for the next monic irreducible in lexicographic order, q = 2.
# Oracle N(y) = #irreducibles of degree n with index < y (simulated by enumeration; the formula is verified in verify.py).
# Cost model of one query: the class vector at modulus m = n - k gives every aligned block of size 2^k and all coarser ones,
# so N(y) costs q^(n - tz(y)) group elements (tz = trailing zeros of y): the x/h law with h = 2^tz.
import numpy as np, sys
from lib import *
def tz(y, n): return n if y == 0 else min(n, (y & -y).bit_length() - 1)
def roundest(lo, hi):      # point of (lo, hi) (exclusive) with most trailing zeros
    k = (hi - lo).bit_length()
    while k >= 0:
        y = ((lo >> k) + 1) << k
        if y < hi: return y
        k -= 1
irr = irreducibles(2, 14)
print("n  irreducibles  queries/irr  cost/x  share of cost at h=1  mean gap")
for n in range(8, 15):
    cum = np.concatenate([[0], np.cumsum(irr[n])]); idx = np.nonzero(irr[n])[0]; x = 2**n
    Q = []; C = []; C1 = []; bad = 0
    for a, nxt in zip(idx[:-1], idx[1:]):
        a = int(a); N0 = int(cum[a+1]); lo = a + 1; q = 0; c = 0.0; c1 = 0.0   # N(a+1) = N0 carried from the previous step
        j = 1
        while True:                      # gallop with round points
            hi = min(x, a + 1 + 2**j); y = hi if hi == x else (roundest(lo, hi + 1) or hi)
            q += 1; cc = 2.0**(n - tz(y, n)); c += cc; c1 += cc * (tz(y, n) == 0)
            if cum[y] > N0: hi = y; break
            lo = y; j += 1
        while hi - lo > 1:               # invariant N(lo) = N0 < N(hi)
            y = roundest(lo, hi); q += 1; cc = 2.0**(n - tz(y, n)); c += cc; c1 += cc * (tz(y, n) == 0)
            if cum[y] > N0: hi = y
            else: lo = y
        if hi - 1 != nxt: bad += 1
        Q.append(q); C.append(c / x); C1.append(c1 / x)
    print(n, len(idx), "%.2f" % np.mean(Q), "%.3f" % np.mean(C), "%.3f" % (np.sum(C1)/np.sum(C)), "%.2f" % np.mean(np.diff(idx)), "wrong", bad)
