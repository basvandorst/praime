"""Repair of the failed clause P3, with no model at all.

P3 priced the mismatch count by a uniform-equidistribution heuristic (eps*l^3) and the
measurement refuted it: the true count is ~30-130x smaller, because the approximant's own
fractional parts {p t^2/q} live on a lattice of spacing 1/q, so no mismatch is possible at
all until eps*t^2 >~ 1/q.  That makes faithfulness EASIER than D1 assumed, so the dichotomy
must be re-tested without the heuristic.

Here: q_zero = the smallest convergent denominator q of alpha = Y/x0^3 for which
floor((p/q) t^2) = floor(alpha t^2) at EVERY t <= l.  The theorem's hypothesis ("a full
period of a/q fits inside the piece") needs q <= l.  So the question is simply whether
q_zero > l, measured, with exact integer arithmetic and no heuristic.
"""
import json, math, random
from fractions import Fraction
from dicho import convergents, piece_length

random.seed(216)


def q_zero(Y, x0, l):
    alpha = Fraction(Y, x0 ** 3)
    x3 = x0 ** 3
    for p, q in convergents(alpha, qmax=l ** 3):
        ok = True
        for t in range(1, l + 1):
            if (Y * t * t) // x3 != (p * t * t) // q:
                ok = False
                break
        if ok:
            return q
    return None


def study(Y, npieces=50, lmin=50):
    A = int(math.isqrt(Y))
    xmin = int((lmin ** 3 * Y) ** 0.25) + 1
    rows = []
    for _ in range(npieces):
        x0 = random.randint(xmin, A)
        l = piece_length(Y, x0)
        if l < lmin:
            continue
        qz = q_zero(Y, x0, l)
        if qz is None:
            continue
        rows.append({"x0": x0, "l": l, "qz": qz, "ratio": qz / l,
                     "logratio": math.log(qz) / math.log(l)})
    return rows


def med(v):
    v = sorted(v)
    return v[len(v) // 2] if v else None


if __name__ == "__main__":
    res = {}
    for Y in (10 ** 8, 10 ** 10, 10 ** 12):
        rows = study(Y)
        res[str(Y)] = {
            "n": len(rows),
            "frac_qz_gt_l": sum(1 for r in rows if r["qz"] > r["l"]) / len(rows),
            "min_ratio": min(r["ratio"] for r in rows),
            "median_ratio": med([r["ratio"] for r in rows]),
            "median_logratio": med([r["logratio"] for r in rows]),
            "median_l": med([r["l"] for r in rows]),
        }
        print(Y, res[str(Y)])
    json.dump(res, open("zero.json", "w"), indent=1)
