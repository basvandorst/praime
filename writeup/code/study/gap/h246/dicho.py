"""P2, P3, P6: the dichotomy between 'faithful rational' and 'full period fits'.

On a degree-2 piece at x0 the quadratic Taylor coefficient of Y/(x0+t) is alpha = Y/x0^3.
Replacing alpha by a convergent a/q changes floor(alpha t^2) at ~ eps*l^3 of the t <= l,
eps = |alpha - a/q|.  So:
  faithful at every t   needs  eps <~ l^-3, hence (best approximation) q >~ l^(3/2);
  a full period inside the piece needs q <= l.
Measured here on real band pieces, exact rationals throughout.
"""
import json, math, random
from fractions import Fraction
from sympy import factorint

random.seed(21)


def convergents(fr, qmax):
    """Convergents p/q of the exact Fraction fr, stopping once q > qmax."""
    num, den = fr.numerator, fr.denominator
    out, (h0, h1, k0, k1) = [], (0, 1, 1, 0)
    while den:
        a = num // den
        h0, h1 = h1, a * h1 + h0
        k0, k1 = k1, a * k1 + k0
        out.append((h1, k1))
        if k1 > qmax:
            break
        num, den = den, num - a * den
    return out


def piece_length(Y, x0):
    return int(round((x0 ** 4 / Y) ** (1.0 / 3.0)))


def h_forms(D):
    n, b = 0, D % 2
    while b * b <= abs(D) / 3.0:
        m = (b * b - D) // 4
        a = max(b, 1)
        while a * a <= m:
            if m % a == 0:
                c = m // a
                if b <= a <= c:
                    n += 1 if (b == 0 or a == b or a == c) else 2
            a += 1
        b += 2
    return n


def study(Y, npieces=100, lmin=50, lcap=12000, want_h=False):
    A = int(math.isqrt(Y))
    xmin = int((lmin ** 3 * Y) ** 0.25) + 1
    rows = []
    for _ in range(npieces):
        x0 = random.randint(xmin, A)
        l = piece_length(Y, x0)
        if l < lmin:
            continue
        alpha = Fraction(Y, x0 ** 3)
        tol = Fraction(1, max(1, l) ** 3)
        cvs = convergents(alpha, qmax=l ** 2)
        # smallest faithful convergent denominator
        qf = None
        for p, q in cvs:
            if abs(alpha - Fraction(p, q)) <= tol:
                qf = q
                break
        if qf is None:
            qf = cvs[-1][1]
        # largest convergent with q <= l, for the mismatch law
        below = [(p, q) for (p, q) in cvs if q <= l]
        mism = eps_l3 = None
        if below:
            p, q = below[-1]
            eps = abs(alpha - Fraction(p, q))
            lt = min(l, lcap)
            mism = sum(1 for t in range(1, lt + 1)
                       if (Y * t * t) // x0 ** 3 != (p * t * t) // q)
            if lt < l:
                mism = mism * l / lt
            eps_l3 = float(eps) * l ** 3
        row = {"x0": x0, "l": l, "qf": qf, "ratio_qf_l": qf / l,
               "logratio": math.log(qf) / math.log(l),
               "mism": mism, "eps_l3": eps_l3,
               "q_below": (below[-1][1] if below else None)}
        if want_h:
            # h(-q) for the faithful denominator, when -qf is a discriminant
            D = -qf if qf % 4 == 3 else -4 * qf
            if abs(D) < 2 * 10 ** 7:
                row["h_qf"] = h_forms(D)
        rows.append(row)
    return rows


def med(v):
    v = sorted(x for x in v if x is not None)
    return v[len(v) // 2] if v else None


if __name__ == "__main__":
    res = {}
    for Y in (10 ** 8, 10 ** 10, 10 ** 12):
        rows = study(Y, want_h=(Y == 10 ** 10))
        frac_gt = sum(1 for r in rows if r["qf"] > r["l"]) / len(rows)
        ratios = [r["mism"] / r["eps_l3"] for r in rows
                  if r["eps_l3"] and r["eps_l3"] > 0 and r["mism"] is not None]
        res[str(Y)] = {
            "n": len(rows),
            "frac_qf_gt_l": frac_gt,
            "median_logratio": med([r["logratio"] for r in rows]),
            "median_ratio_qf_l": med([r["ratio_qf_l"] for r in rows]),
            "median_l": med([r["l"] for r in rows]),
            "median_mism_over_epsl3": med(ratios),
            "n_mism": len(ratios),
            "median_h_qf": med([r.get("h_qf") for r in rows]),
        }
        print(Y, res[str(Y)])
    json.dump(res, open("dicho.json", "w"), indent=1)
