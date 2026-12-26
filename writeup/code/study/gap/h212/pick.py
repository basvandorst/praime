#!/usr/bin/env python3
"""h212: choose the structured Y-samples for P4.
(iii) arithmetic progressions, (iv) smooth Y, (v) the divisor-heavy set (Lemma E1's set of section 240:
large d(Y-1)+d(Y)+d(Y+1), and separately large band-divisor count over the block).
Usage: pick.py Y0 LEN X NSAMP out.json"""
import sys, json
import numpy as np

Y0, LEN, X, NS, out = int(float(sys.argv[1])), int(float(sys.argv[2])), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]

# segmented divisor-count sieve on [Y0, Y0+LEN): divisors in pairs (q, n/q), q <= sqrt(n)
d = np.zeros(LEN, dtype=np.int32)
lim = int((Y0 + LEN) ** 0.5) + 1
for q in range(1, lim + 1):
    lo = max(Y0, q * q)                       # only n >= q^2, so q <= sqrt(n)
    start = ((lo + q - 1) // q) * q
    if start >= Y0 + LEN:
        continue
    idx = np.arange(start, Y0 + LEN, q) - Y0
    d[idx] += 2                               # q and n/q
    if q * q >= Y0:                           # n = q^2 counted twice
        d[q * q - Y0] -= 1

trip = d[:-2].astype(np.int64) + d[1:-1] + d[2:]     # d(Y-1)+d(Y)+d(Y+1) with Y = Y0+1+i
order = np.argsort(-trip)
heavy = [int(Y0 + 1 + i) for i in order[:NS]]
light = [int(Y0 + 1 + i) for i in np.argsort(trip)[:NS]]

# band-divisor count over the block, for the same range (the quantity Lemma E1 actually bounds)
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
def dband(Y):
    return int(np.sum(Y % xs == 0))
hb = sorted(((dband(y - 1) + dband(y) + dband(y + 1), y) for y in heavy[:200]), reverse=True)

# smooth Y: products of 2,3,5,7 in the range
smooth = []
p = [2, 3, 5, 7]
def gen(v, i):
    if v >= Y0 + LEN:
        return
    if v >= Y0:
        smooth.append(int(v))
    for q in p[i:]:
        gen(v * q, p.index(q))
gen(1, 0)
smooth = sorted(set(smooth))

res = dict(Y0=Y0, LEN=LEN, X=X,
           d_mean=float(d.mean()), d_max=int(d.max()),
           heavy=heavy[:NS], heavy_trip=[int(trip[i]) for i in order[:NS]],
           light=light[:NS],
           heavy_band=[[a, b] for a, b in hb[:NS]],
           smooth=smooth[:NS])
json.dump(res, open(out, "w"), indent=1)
print("d mean", round(d.mean(), 2), "max", int(d.max()),
      "heavy trip top5", res["heavy_trip"][:5], "smooth", len(smooth), smooth[:5])
