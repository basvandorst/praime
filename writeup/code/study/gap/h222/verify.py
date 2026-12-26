"""h222 independent verification (CLAUDE.md second-script rule).

Recomputes, by different routes than classnum.py / exact.py:
 (V1) S(a,p) via the quadratic-residue form  sum_t (a t^2 mod p) = 2 sum_{r in QR} (a r mod p),
      instead of a direct residue loop.
 (V2) h(-p) via PARI's qfbclassno if cypari2 is importable, else via a second reduced-form
      enumeration ordered (a, then b) instead of (b, then a).
 (V3) the parabola reciprocity by brute-force lattice-point counting under y = alpha t^2.
 (V4) the ladder tolerance claim: on real band pieces, the least denominator q of a rational
      quadratic coefficient that still matches floor(Y/t) on the whole piece exceeds the piece
      length -- so no full period fits inside a piece (exploratory, not registered).
"""
from fractions import Fraction
import json
import sys

from sympy import primerange, legendre_symbol as _ls


def chi(a, p):
    return int(_ls(a, p))


def S_direct(a, q):
    return sum((a * t * t) // q for t in range(q))


def S_via_QR(a, p):
    """S(a,p) = a(p-1)(2p-1)/6 - (1/p) * [2 sum_{r in QR} (a r mod p)]."""
    qrs = sorted({(t * t) % p for t in range(1, p)})
    resid = 2 * sum((a * r) % p for r in qrs)
    total = Fraction(a * (p - 1) * (2 * p - 1), 6) - Fraction(resid, p)
    assert total.denominator == 1, (a, p, total)
    return int(total)


def h_forms_a_first(D):
    """Reduced forms of discriminant D < 0, enumerated by a then b."""
    assert D < 0
    h = 0
    a = 1
    while 3 * a * a <= -D:
        b = -a + 1
        while b <= a:
            t = b * b - D
            if t % (4 * a) == 0:
                c = t // (4 * a)
                if c >= a and -a < b <= a:
                    if not (c == a and b < 0):
                        h += 1
            b += 1
        a += 1
    return h


def h_pari(D):
    try:
        import cypari2
        pari = cypari2.Pari()
        return int(pari.qfbclassno(D))
    except Exception:
        return None


def brute_parabola(alpha, N):
    """sum_{t<N} floor(alpha t^2) by counting lattice points (t, y), 1 <= y <= alpha t^2."""
    tot = 0
    for t in range(N):
        y = 1
        lim = alpha * t * t
        # count integers 1..floor(lim)
        k = int(lim)
        while Fraction(k + 1) <= lim:
            k += 1
        while Fraction(k) > lim:
            k -= 1
        tot += max(0, k)
    return tot


def main():
    out = {"V1": {"n": 0, "fail": 0}, "V2": {"n": 0, "fail": 0, "pari": None},
           "V3": {"n": 0, "fail": 0}, "V4": []}

    pari_used = h_pari(-7)
    out["V2"]["pari"] = pari_used is not None

    for p in primerange(5, 400):
        if p % 4 != 3:
            continue
        # V1
        for a in (1, 2, 3, p - 1):
            if a % p == 0:
                continue
            out["V1"]["n"] += 1
            if S_direct(a, p) != S_via_QR(a, p):
                out["V1"]["fail"] += 1
        # V2
        h_a = h_forms_a_first(-p)
        h_p = h_pari(-p)
        out["V2"]["n"] += 1
        # recover h from the floor sum, as the section claims
        a = 1
        rec = chi(a, p) * (Fraction(S_direct(a, p))
                           - (Fraction(a * (p - 1) * (2 * p - 1), 6) - Fraction(p - 1, 2)))
        ref = h_p if h_p is not None else h_a
        if Fraction(ref) != rec or (h_p is not None and h_p != h_a):
            out["V2"]["fail"] += 1
            out["V2"].setdefault("rows", []).append({"p": p, "h_a_first": h_a, "h_pari": h_p,
                                                     "recovered": str(rec)})

    # V3
    import random
    rnd = random.Random(99)
    for _ in range(25):
        alpha = Fraction(rnd.randint(1, 40), rnd.randint(1, 40))
        N = rnd.randint(3, 60)
        lhs = brute_parabola(alpha, N)
        M = int(alpha * (N - 1) ** 2)
        # dual by its own definition: sum_{y<=M} ceil(sqrt(y/alpha))
        ds = 0
        for y in range(1, M + 1):
            k = 0
            while alpha * k * k < y:
                k += 1
            ds += k
        out["V3"]["n"] += 1
        if lhs != N * M - ds:
            out["V3"]["fail"] += 1

    # V4: least denominator that still matches floor(Y/t) on a whole degree-2 piece
    for Y, x0 in ((10 ** 8, 3000), (10 ** 8, 9000), (10 ** 10, 30000), (10 ** 10, 90000)):
        ell = int(round((x0 ** 4 / Y) ** (1 / 3)))
        ell = max(ell, 4)
        xs = list(range(x0, x0 + ell))
        target = [Y // t for t in xs]
        # exact Taylor-type interpolation through three points, then test the whole piece
        # and find the least q such that some a/q for the quadratic coefficient still matches.
        best = None
        for q in range(1, 4 * ell + 1):
            found = False
            # quadratic coefficient near Y/x0^3; scan a few candidates a/q around it
            centre = Fraction(Y, x0 ** 3)
            a_lo = int(centre * q) - 2
            for a in range(max(a_lo, 0), a_lo + 5):
                alpha = Fraction(a, q)
                # fit beta, gamma exactly from the two endpoints to give the best chance
                t0, t1 = 0, ell - 1
                v0, v1 = target[0], target[-1]
                # gamma = v0 + 1/2 shift; solve for beta from endpoint match of the real polynomial
                beta = Fraction(v1 - v0, t1) - alpha * t1
                gamma = Fraction(v0)
                ok = all(int(alpha * k * k + beta * k + gamma) == target[k] for k in range(ell))
                if ok:
                    found = True
                    break
            if found:
                best = q
                break
        out["V4"].append({"Y": Y, "x0": x0, "ell": ell, "least_q": best,
                          "q_over_ell": None if best is None else round(best / ell, 3),
                          "taylor_denominator": x0 ** 3})

    print(json.dumps(out, indent=1)[:3000])
    with open("verify.json", "w") as f:
        json.dump(out, f, indent=1)
    bad = out["V1"]["fail"] + out["V2"]["fail"] + out["V3"]["fail"]
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
