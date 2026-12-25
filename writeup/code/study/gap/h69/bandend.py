"""Band-end effect: V(full band) vs V(sub-band 1) + V(sub-band 2), split at the geometric middle. Difference = O(1)?"""
import numpy as np
from math import isqrt, log
from verts_seq import lower_hull_count
def V(Y, lo, hi):
    aa = np.arange(lo + 1, hi + 1, dtype=np.int64)
    return lower_hull_count(aa, Y // aa + 1)
rng = np.random.default_rng(3)
for Y0 in [10**8, 10**9, 10**10]:
    diffs = []
    for Y in rng.integers(Y0, 2*Y0, size=20):
        Y = int(Y); A = isqrt(Y); z = int(round(Y**0.41)); m = isqrt(z*A)
        d = V(Y, z, A) - V(Y, z, m) - V(Y, m, A)
        diffs.append(d)
    print(Y0, "V(full) - V1 - V2:", diffs, " mean", np.mean(diffs), " V(full)~", V(Y, z, A))
