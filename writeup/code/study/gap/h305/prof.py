import os, sys, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from xl import xlevel
from harm import tm

def one(Y, M=2000):
    d = xlevel(Y)
    u = d['u'][d['narrow_x']]; N = u.size
    T = tm(u, M)
    w = T / (math.pi * np.arange(1, M + 1))
    tot = w.sum()
    oct_ = {}
    lo = 1
    while lo <= M:
        hi = min(M, 2 * lo - 1)
        oct_[f"{lo}-{hi}"] = round(float(w[lo - 1:hi].sum() / tot), 4)
        lo *= 2
    # how many consecutive gaps fall below 1/M  (large-sieve resolution)
    us = np.sort(np.mod(u, 1.0)); g = np.diff(us)
    frac_below = float((g < 1.0 / M).mean())
    return dict(Y=Y, N=N, W=float(tot), octaves=oct_,
                frac_gaps_below_1overM=frac_below,
                mean_gap_times_M=float(g.mean() * M))

res = [one(Y) for Y in (10**8, 10**9, 10**10)]
print(json.dumps(res, indent=1))
json.dump(res, open('prof.json', 'w'), indent=1)
