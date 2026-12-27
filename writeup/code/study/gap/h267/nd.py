"""h267 / idea 44: is the ND3 floor pointwise in Y (so that it binds every Las Vegas run)
or only an average over Y (so that a random choice could evade it)?

ND(Y,M) = {x <= A : ||Y/x|| < 1/M}, tested in exact integers as M*min(r, x-r) < x, r = Y mod x.
Per-Y quantity: min_M [ M + |ND(Y,M)| ], compared with 2*sqrt(2)*Y^(1/4) (section 293, ND3).

Exactness: the membership test is integer-only. The float t = x/mn is used ONLY to sort, and
every reported count is recomputed from the integer test at the minimising M.
"""
import json
import math
import random
import sys

import numpy as np


def nd_profile(Y, mcap):
    A = math.isqrt(Y)
    x = np.arange(1, A + 1, dtype=np.int64)
    r = Y % x
    mn = np.minimum(r, x - r)              # integer, 0 exactly at divisors of Y
    div = mn == 0
    safe = np.where(div, 1, mn)
    t = x.astype(np.float64) / safe        # x in ND(Y,M) iff M < x/mn
    t[div] = np.inf
    ts = np.sort(t)
    Ms = np.arange(1, mcap + 1, dtype=np.int64)
    # |ND(Y,M)| = #{x : t_x > M}
    cnt = len(ts) - np.searchsorted(ts, Ms.astype(np.float64), side="right")
    tot = Ms + cnt
    i = int(np.argmin(tot))
    Mstar = int(Ms[i])
    # recompute the count at M* from the integer test alone
    exact = int(np.count_nonzero(Mstar * mn < x))
    assert exact == int(cnt[i]), (Y, Mstar, exact, int(cnt[i]))
    return int(tot[i]), Mstar, exact, int(np.count_nonzero(div))


def run(scale, n, seed, mcapf=8.0):
    random.seed(seed)
    out = []
    for _ in range(n):
        Y = random.randrange(scale, 2 * scale)
        mcap = max(32, int(mcapf * Y ** 0.25))
        tot, Mstar, cnt, ndiv = nd_profile(Y, mcap)
        floor = 2.0 * (2.0 ** 0.5) * Y ** 0.25
        out.append(
            dict(Y=Y, total=tot, Mstar=Mstar, ndcount=cnt, ndiv=ndiv,
                 ratio=tot / floor, mratio=Mstar / (2.0 ** 0.5 * Y ** 0.25))
        )
    return out


if __name__ == "__main__":
    heldout = len(sys.argv) > 1 and sys.argv[1] == "heldout"
    plan = [(10 ** 13, 30, 913)] if heldout else [(10 ** 8, 200, 11), (10 ** 10, 100, 12), (10 ** 12, 30, 13)]
    res = {}
    for scale, n, seed in plan:
        rows = run(scale, n, seed)
        rr = [z["ratio"] for z in rows]
        mm = [z["mratio"] for z in rows]
        res[str(scale)] = dict(
            n=n, min_ratio=min(rr), max_ratio=max(rr),
            med_ratio=float(np.median(rr)), violations=sum(1 for v in rr if v < 1.0),
            min_mratio=min(mm), max_mratio=max(mm), med_mratio=float(np.median(mm)),
            rows=rows[:5],
        )
        print(scale, "n=%d" % n, "ratio min/med/max = %.4f %.4f %.4f" % (min(rr), float(np.median(rr)), max(rr)),
              "violations", res[str(scale)]["violations"],
              "| M*/(sqrt2 Y^1/4) med %.3f" % float(np.median(mm)))
    with open("nd_heldout.json" if heldout else "nd_main.json", "w") as f:
        json.dump(res, f, indent=1)
