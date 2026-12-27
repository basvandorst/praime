"""Idea 37: the decision form. Alternation counts of the window decision, and gap supply.

Dec_h(y) = 1 iff (y, y+h] contains a prime.  Zero-runs of Dec_h are [p_i, p_{i+1}-h-1],
non-empty iff the gap p_{i+1}-p_i >= h+1.  Exact integers throughout.
"""
import json, math, sys
import numpy as np


def primes_upto(n):
    s = np.ones(n + 1, dtype=bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = False
    return np.flatnonzero(s)


def primes_in(lo, hi, seg=10 ** 7):
    """All primes in [lo, hi], segmented. Returns int64 array."""
    base = primes_upto(int(hi ** 0.5) + 1)
    out = []
    a = lo
    while a <= hi:
        b = min(a + seg - 1, hi)
        s = np.ones(b - a + 1, dtype=bool)
        for p in base:
            start = max(p * p, ((a + p - 1) // p) * p)
            if start > b:
                continue
            s[start - a::p] = False
        if a <= 1:
            s[:max(0, 2 - a)] = False
        out.append(np.flatnonzero(s).astype(np.int64) + a)
        a = b + 1
    return np.concatenate(out)


def alternations_direct(lo, hi, h, pr):
    """Count alternations of Dec_h over integer y in [lo, hi], by direct scan (vectorised).

    Dec_h(y) = 1 iff next prime > y is <= y+h.  Built from a prime indicator on [lo, hi+h].
    """
    n = hi - lo + 1 + h
    ind = np.zeros(n + 1, dtype=np.int32)
    sel = pr[(pr > lo) & (pr <= hi + h)]
    ind[sel - lo] = 1
    c = np.cumsum(ind)                      # c[k] = #primes in (lo-1 .. lo+k]
    # #primes in (y, y+h] = c[y+h-lo] - c[y-lo]
    ys = np.arange(lo, hi + 1) - lo
    dec = (c[ys + h] - c[ys]) >= 1
    return int(np.count_nonzero(dec[1:] != dec[:-1])), int(np.count_nonzero(~dec))


def run(X, hs, direct=True, label=""):
    lo, hi = X, 2 * X
    pr = primes_in(lo - 1, hi + max(hs) + 1)
    inside = pr[(pr >= lo) & (pr <= hi)]
    gaps = np.diff(pr[(pr >= lo - 1)])
    gaps = gaps[: len(gaps)]
    lnX = math.log(X)
    res = {"X": X, "n_primes": int(len(inside)), "ln X": lnX, "ln^2 X": lnX ** 2,
           "max_gap": int(gaps.max()), "max_gap/ln^2X": float(gaps.max() / lnX ** 2),
           "frac_gap_gt_lnX": float(np.count_nonzero(gaps > lnX) / len(gaps)),
           "rows": []}
    for h in hs:
        runs = int(np.count_nonzero(gaps >= h + 1))
        row = {"h": h, "runs_from_gaps": runs}
        if direct:
            alt, zeros = alternations_direct(lo, hi, h, pr)
            row.update({"alternations": alt, "ratio_alt_over_runs": (alt / runs) if runs else None,
                        "zero_count": zeros})
        res["rows"].append(row)
    json.dump(res, open("mine_%s.json" % label, "w"), indent=1)
    print("X=%g  primes=%d  max_gap=%d (%.3f ln^2X)  frac(gap>lnX)=%.4f"
          % (X, len(inside), gaps.max(), gaps.max() / lnX ** 2, res["frac_gap_gt_lnX"]))
    for r in res["rows"]:
        print("   h=%-5d runs=%-7d alt=%-8s ratio=%s"
              % (r["h"], r["runs_from_gaps"], r.get("alternations", "-"),
                 ("%.4f" % r["ratio_alt_over_runs"]) if r.get("ratio_alt_over_runs") else "-"))
    return res


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "main"
    HS = [1, 2, 4, 8, 16, 32, 64, 128, 256]
    if which == "main":
        run(10 ** 6, HS, True, "1e6")
        run(10 ** 7, HS, True, "1e7")
    elif which == "heldout":
        heldout()

# held-out scale, run only after the verdict was hashed
def heldout():
    return run(10 ** 8, [1, 2, 4, 8, 16, 32, 64, 128, 256, 512], True, "1e8")
