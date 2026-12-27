"""h237 R2-R5: the box the integer points live in, the window, and the zero set.

For each Y: top octave x in (X, 2X], X = floor(sqrt(Y)/2).  Minimiser k_x, j_x, b_x; vertex indicator
checked against gap/h210/safe.py.  Reports
  R3 the box eccentricity max(x)/max(q) over the VERTEX events, and max|a| there,
  R4 the window median(b_x) * Y^(1/6),
  R5 the number of (q,a,x) with q <= K_0, x in the octave and a x^2 = q Y (the form's zero set), and
     for each hit whether gcd(x^2, Y) >= Y/K_0 (a band-divisor event of Lemma E1).
"""
import json
import sys
import numpy as np
from math import gcd, isqrt

sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h210")
from safe import best_exact  # noqa: E402


def one_Y(Y, check_safe=False):
    X = int(np.sqrt(Y) / 2)
    x = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    xf = x.astype(np.float64)
    x2 = x * x
    r = Y % x2
    bp = r / (xf ** 2)
    al = (Y % x) / xf
    g = Y / xf ** 3
    K0 = 1.1447 * g ** (-1.0 / 3.0)
    kmax = int(np.ceil(1.25 * K0.max())) + 2
    best = np.full(x.shape, np.inf); kb = np.zeros(x.shape, dtype=np.int64)
    for k in range(1, kmax + 1):
        t = np.mod(k * bp, 1.0)
        v = k * k * g + np.minimum(t, 1.0 - t)
        u = v < best; best[u] = v[u]; kb[u] = k
    b = best
    ind = al >= 1.0 - b
    n = Y // x2
    jb = np.rint(kb * bp).astype(np.int64)
    a = kb * n + jb

    res = {"Y": Y, "ncol": int(x.size), "K0_top": float(K0[-1]), "V": int(ind.sum()),
           "median_b_Y16": float(np.median(b) * Y ** (1.0 / 6.0)),
           "mean_b_Y16": float(b.mean() * Y ** (1.0 / 6.0))}
    if ind.any():
        res["max_x_vert"] = int(x[ind].max()); res["max_q_vert"] = int(kb[ind].max())
        res["max_a_vert"] = int(np.abs(a[ind]).max())
        res["ecc"] = float(x[ind].max() / kb[ind].max())
        res["ecc_over_Y13"] = float(res["ecc"] / Y ** (1.0 / 3.0))
        res["max_a_over_Y16"] = float(res["max_a_vert"] / Y ** (1.0 / 6.0))
    if check_safe:
        ind2, a2, _, _, _, _ = best_exact(Y, xf)
        res["safe_diff_cols"] = int(np.count_nonzero(ind.astype(np.int8) - ind2))
        res["safe_max_da"] = float(np.max(np.abs((1.0 - b) - a2)))

    # R5: zero set  a x^2 = q Y  with q <= K0, x in the octave.  x^2 = qY/a, so for each (q,a) test
    # whether qY/a is a perfect square with root in (X, 2X].  Equivalently loop x and test x^2 | qY.
    Kt = int(np.ceil(K0.max()))
    hits = []
    for q in range(1, Kt + 1):
        qY = q * Y
        # x^2 must divide qY with quotient a; x in (X,2X]
        # candidates: x^2 | qY  =>  x | isqrt-ish; test directly via gcd of x^2 with qY
        pass
    # direct and cheap: a = qY/x^2 integral means x^2 | qY
    for q in range(1, Kt + 1):
        qY = q * Y
        div = (qY % x2) == 0
        if div.any():
            for xi in x[div]:
                hits.append({"q": q, "x": int(xi), "a": int(qY // (int(xi) ** 2)),
                             "gcd_x2_Y": int(gcd(int(xi) ** 2, Y))})
    res["n_zero"] = len(hits)
    res["zero_hits"] = hits[:8]
    res["zero_all_divisor_events"] = all(h["gcd_x2_Y"] >= Y / K0.max() for h in hits)
    return res


def run(e, nY, seed, check_safe=False):
    rng = np.random.default_rng(seed)
    base = 10 ** e
    Ys = base + rng.integers(0, int(0.2 * base), size=nY)
    rows = [one_Y(int(Y), check_safe=(check_safe and i == 0)) for i, Y in enumerate(Ys)]
    keys = ["ecc", "ecc_over_Y13", "max_a_over_Y16", "median_b_Y16", "mean_b_Y16", "n_zero", "V"]
    agg = {}
    for k in keys:
        v = np.array([r[k] for r in rows if k in r], dtype=float)
        agg[k] = [float(v.mean()), float(v.std(ddof=1) / np.sqrt(v.size)) if v.size > 1 else 0.0]
    agg["_frac_zero_free"] = float(np.mean([r["n_zero"] == 0 for r in rows]))
    agg["_all_hits_divisor_events"] = all(r["zero_all_divisor_events"] for r in rows)
    if check_safe:
        agg["_safe_diff_cols"] = rows[0].get("safe_diff_cols")
        agg["_safe_max_da"] = rows[0].get("safe_max_da")
    return agg, rows


if __name__ == "__main__":
    e = int(sys.argv[1]); nY = int(sys.argv[2]); seed = int(sys.argv[3])
    chk = len(sys.argv) > 4 and sys.argv[4] == "check"
    agg, rows = run(e, nY, seed, check_safe=chk)
    json.dump({"agg": agg, "rows": rows}, open("a%d.json" % e, "w"), indent=1)
    for k, v in agg.items():
        if isinstance(v, list):
            print("%-20s %14.5f +- %.5f" % (k, v[0], v[1]))
        else:
            print("%-20s %s" % (k, v))
