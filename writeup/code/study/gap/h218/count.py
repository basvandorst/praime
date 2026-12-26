"""P4: greedy maximal partition near the threshold, and the exponent.

Near x = Y^(1/(d+2)) the piece length is O(d), so the piece count there is proportional to the
length of the range: this is the content of the lower bound.  We measure the exact greedy count on
[z, 2z], z = Y^(1/(d+2)), by the LP predicate of piece_len.py, and fit its exponent in Y.

Also computes the lower-bound weight sum over the whole band and the bound it gives.
"""
import json
import math

import numpy as np

from piece_len import C_d, ell, feasible, longest, xstar


def greedy_count(Y, lo, hi, d, cap):
    """Exact greedy maximal partition of the integers in [lo, hi): piece count and lengths."""
    x = lo
    lens = []
    while x < hi:
        L, _ = longest(Y, x, d, min(cap, hi - x))
        lens.append(L)
        x += L
    return lens


def weight_sum(Y, z, A, d):
    """sum_{z < x <= A} min(1, 1/ell_d(x)), exactly by summation (band is short enough)."""
    xs = np.arange(int(z) + 1, int(A) + 1, dtype=np.float64)
    if xs.size == 0:
        return 0.0
    return float(np.minimum(1.0, 1.0 / (xs ** (d + 2) / Y) ** (1.0 / (d + 1))).sum())


def main():
    out = {"greedy": {}, "weights": {}, "fits": {}}
    Ys = [10**6 + 3, 10**7 + 9, 10**8 + 7, 10**9 + 7, 10**10 + 19]
    for d in (1, 2, 3):
        rec = []
        for Y in Ys:
            z = xstar(Y, d) / (math.factorial(d + 1) / 2 ** (d + 1)) ** (1.0 / (d + 2))
            z = Y ** (1.0 / (d + 2))              # the balance point of idea 17
            lo, hi = int(z) + 1, int(2 * z) + 1
            lens = greedy_count(Y, lo, hi, d, 4000)
            A = math.isqrt(Y)
            W = weight_sum(Y, z, A, d)
            Wd = max(2 * (d + 1), 4 * C_d(d))
            rec.append({
                "Y": Y, "z": round(z, 2), "range": [lo, hi],
                "pieces_on_[z,2z]": len(lens),
                "mean_len": round(float(np.mean(lens)), 3),
                "max_len": int(max(lens)),
                "pieces_per_unit": round(len(lens) / (hi - lo), 4),
                "weight_sum_band": round(W, 2),
                "lower_bound_E_plus_z": round(W / Wd, 2),
                "upper_bound_idea17": round((d + 1) * Y ** (1.0 / (d + 1))
                                            * z ** (-1.0 / (d + 1)), 2),
                "Y_pow_1_over_d_plus_2": round(Y ** (1.0 / (d + 2)), 2)})
            print(f"d={d} Y={Y:.0e} z={z:.1f} pieces[z,2z]={len(lens)} "
                  f"mean_len={np.mean(lens):.2f} max={max(lens)} "
                  f"weight={W:.1f} LB={W/Wd:.1f}", flush=True)
        out["greedy"][d] = rec
        # exponent fit: pieces on [z,2z] against Y
        ys = np.log([r["Y"] for r in rec])
        es = np.log([r["pieces_on_[z,2z]"] for r in rec])
        slope, intercept = np.polyfit(ys, es, 1)
        # and the weight sum's exponent
        ws = np.log([r["weight_sum_band"] for r in rec])
        wslope, _ = np.polyfit(ys, ws, 1)
        out["fits"][d] = {"slope_pieces": round(float(slope), 4),
                          "predicted_1_over_d_plus_2": round(1.0 / (d + 2), 4),
                          "slope_weight_sum": round(float(wslope), 4),
                          "intercept": round(float(intercept), 4)}
        print(f"  d={d}: fitted exponent {slope:.4f} vs 1/(d+2)={1/(d+2):.4f}; "
              f"weight-sum exponent {wslope:.4f}", flush=True)
    with open("count.json", "w") as fh:
        json.dump(out, fh, indent=1)


if __name__ == "__main__":
    main()
