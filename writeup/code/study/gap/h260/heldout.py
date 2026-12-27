"""Held-out scale X = 1e8: segmented direct scan of the decision's alternations."""
import json, math
import numpy as np
from mine import primes_in


def alternations_segmented(lo, hi, h, pr, seg=10 ** 7):
    alt = 0; zeros = 0; prev = None
    a = lo
    while a <= hi:
        b = min(a + seg - 1, hi)
        n = b - a + 1 + h
        ind = np.zeros(n + 1, dtype=np.int32)
        sel = pr[(pr > a) & (pr <= b + h)]
        ind[sel - a] = 1
        c = np.cumsum(ind)                       # int32: counts well under 2^31
        ys = np.arange(0, b - a + 1)
        dec = (c[ys + h] - c[ys]) >= 1
        alt += int(np.count_nonzero(dec[1:] != dec[:-1]))
        if prev is not None and prev != bool(dec[0]):
            alt += 1
        prev = bool(dec[-1])
        zeros += int(np.count_nonzero(~dec))
        del ind, c, dec
        a = b + 1
    return alt, zeros


if __name__ == "__main__":
    X = 10 ** 8; lo, hi = X, 2 * X
    HS = [1, 2, 4, 8, 16, 32, 64, 128, 256, 512]
    pr = primes_in(lo - 1, hi + max(HS) + 2)
    g = np.diff(pr)
    lnX = math.log(X)
    res = {"X": X, "n_primes": int(np.count_nonzero((pr >= lo) & (pr <= hi))),
           "max_gap": int(g.max()), "ln^2X": lnX ** 2,
           "max_gap/ln^2X": float(g.max() / lnX ** 2),
           "frac_gap_gt_lnX": float(np.count_nonzero(g > lnX) / len(g)), "rows": []}
    print("X=1e8 primes=%d max_gap=%d (%.3f ln^2X) frac(gap>lnX)=%.4f"
          % (res["n_primes"], res["max_gap"], res["max_gap/ln^2X"], res["frac_gap_gt_lnX"]))
    p_in = pr[(pr >= lo) & (pr <= hi)]
    nxt = pr[np.searchsorted(pr, p_in, side="right")]
    for h in HS:
        runs_in = int(np.count_nonzero((nxt - p_in >= h + 1) & (nxt - h - 1 <= hi)))
        alt, zeros = alternations_segmented(lo, hi, h, pr)
        res["rows"].append({"h": h, "alternations": alt, "runs_inside": runs_in,
                            "diff": alt - 2 * runs_in, "zero_count": zeros})
        print("   h=%-5d alt=%-10d 2*runs=%-10d diff=%d" % (h, alt, 2 * runs_in, alt - 2 * runs_in))
    json.dump(res, open("heldout_1e8.json", "w"), indent=1)
