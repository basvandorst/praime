# H2/H3: lower hull of the outside points (x, floor(Y/x)+1), x in [1, sqrt Y], for Y=p and Y=p+h:
# how many columns change, how many hull vertices differ, where they sit.
import numpy as np, sys, math
from math import isqrt
def hull(Y, N):
    x = np.arange(1, N+1, dtype=np.int64); y = Y//x + 1
    xs = x.tolist(); ys = y.tolist(); h = []
    for px, py in zip(xs, ys):
        while len(h) >= 2:
            (x1,y1),(x2,y2) = h[-2], h[-1]
            if (x2-x1)*(py-y1) - (y2-y1)*(px-x1) <= 0: h.pop()
            else: break
        h.append((px,py))
    return h, y
for e in (8, 10, 12):
    p = int(__import__('sympy').nextprime(10**e)); N = isqrt(p)
    h0, y0 = hull(p, N); S0 = set(h0); xv0 = np.array([v[0] for v in h0])
    cb = round(p**(1/3))
    print("p=%d sqrt=%d vertices=%d (p^(1/3)=%d) vertices with x>p^(1/3): %d"%(p,N,len(h0),cb,int((xv0>cb).sum())))
    for hh in (2, 10, 100, 10**4):
        h1, y1 = hull(p+hh, N); S1 = set(h1)
        ch = np.nonzero(y1 != y0)[0] + 1           # changed columns = divisors a<=sqrt of window numbers
        diff = S0 ^ S1; dx = np.array(sorted({v[0] for v in diff}))
        gone = len(S0 - S1); new = len(S1 - S0)
        # sparse zone only (x > 2h and x > p^(1/3)): there every column change is 0/1
        far = dx[dx > max(2*hh, cb)]; chfar = ch[ch > max(2*hh, cb)]
        # is every differing vertex within a few hull edges of a changed column?
        if len(far) and len(chfar):
            idx = np.searchsorted(xv0, far); idc = np.searchsorted(xv0, chfar)
            dist = np.array([np.abs(idc - i).min() for i in idx]); mx = int(dist.max())
        else: mx = -1
        # how many changed columns sit ON a vertex of the hull of p (the only ones the hull of p sees as its own points)
        onv = int(np.isin(chfar, xv0).sum())
        print("  h=%5d changed cols=%6d (h ln p/2=%.0f)  vertices gone=%5d new=%5d  frac of hull differing=%.4f | zone x>max(2h,p^1/3): changed cols=%d, of them hull vertices=%d, differing vertices=%d, max edge-distance to a changed col=%d"%(hh,len(ch),hh*math.log(p)/2,gone,new,gone/len(h0),len(chfar),onv,len(far),mx))
