"""h222 P2/P3: the full-period quadratic floor sum and the class number.

S(a,q) = sum_{t=0}^{q-1} floor(a t^2 / q), exact integer arithmetic throughout.
Claim (P2), p = 3 mod 4 prime, p > 3, gcd(a,p) = 1:
    S(a,p) = a(p-1)(2p-1)/6 - (p-1)/2 + chi(a) h(-p).
Claim (P3), p = 1 mod 4 prime:
    S(a,p) = a(p-1)(2p-1)/6 - (p-1)/2.

h(-p) is computed two independent ways: by counting reduced forms of discriminant -p,
and by Dirichlet's elementary formula h = (1/(2-chi(2))) sum_{0<n<p/2} chi(n).
"""
from fractions import Fraction
import json
import sys

from sympy import primerange
from sympy import legendre_symbol as _ls


def legendre_symbol(a, p):
    return int(_ls(a, p))


def S_exact(a, q):
    """sum_{t<q} floor(a t^2 / q), exact."""
    return sum((a * t * t) // q for t in range(q))


def main_term(a, p):
    """a(p-1)(2p-1)/6 - (p-1)/2 as an exact Fraction."""
    return Fraction(a * (p - 1) * (2 * p - 1), 6) - Fraction(p - 1, 2)


def h_reduced_forms(D):
    """Class number of the (fundamental) discriminant D < 0 by counting reduced forms."""
    assert D < 0 and D % 4 in (0, 1)
    h = 0
    b = D % 2
    while b * b <= abs(D) / 3.0 + 1:
        t = (b * b - D)
        if t % 4 == 0:
            ac = t // 4
            a = max(b, 1)
            while a * a <= ac:
                if ac % a == 0:
                    c = ac // a
                    if a <= c and -a < b <= a:
                        if b >= 0 or (abs(b) != a and a != c):
                            h += 1 if (b == 0 or abs(b) == a or a == c) else 2
                a += 1
        b += 2
    return h


def h_dirichlet(p):
    """h(-p) = (1/(2 - chi(2))) sum_{0<n<p/2} chi(n), for p = 3 mod 4, p > 3."""
    chi2 = legendre_symbol(2, p)
    s = sum(legendre_symbol(n, p) for n in range(1, (p + 1) // 2))
    num, den = s, 2 - chi2
    assert num % den == 0, (p, s, den)
    return num // den


def main():
    out = {"P2": [], "P3": [], "p3_exception": None, "fail2": 0, "fail3": 0,
           "h_mismatch": 0, "n2": 0, "n3": 0}
    for p in primerange(5, 2000):
        if p % 4 == 3:
            h1 = h_reduced_forms(-p)
            h2 = h_dirichlet(p)
            if h1 != h2:
                out["h_mismatch"] += 1
                out["P2"].append({"p": p, "h_forms": h1, "h_dirichlet": h2, "note": "h mismatch"})
                continue
            h = h1
            avals = [1, 2, 3, 5, 7, p - 1, p - 2, (p + 1) // 2, 11, 13]
            for a in avals:
                if a % p == 0 or a <= 0:
                    continue
                lhs = S_exact(a, p)
                chi = legendre_symbol(a, p)
                rhs = main_term(a, p) + chi * h
                out["n2"] += 1
                if Fraction(lhs) != rhs:
                    out["fail2"] += 1
                    out["P2"].append({"p": p, "a": a, "lhs": lhs, "rhs": str(rhs),
                                      "chi": chi, "h": h})
        else:
            avals = [1, 2, 3, 5, 7, p - 1, p - 2, (p + 1) // 2]
            for a in avals:
                if a % p == 0 or a <= 0:
                    continue
                lhs = S_exact(a, p)
                rhs = main_term(a, p)
                out["n3"] += 1
                if Fraction(lhs) != rhs:
                    out["fail3"] += 1
                    out["P3"].append({"p": p, "a": a, "lhs": lhs, "rhs": str(rhs)})

    # the registered p = 3 exception
    p = 3
    s_nchi = sum(n * legendre_symbol(n, p) for n in range(1, p))
    out["p3_exception"] = {"sum_n_chi": s_nchi, "minus_p_h": -p * h_reduced_forms(-3),
                           "h(-3)_forms": h_reduced_forms(-3),
                           "S(1,3)": S_exact(1, 3), "main_term": str(main_term(1, 3))}

    # the underlying identity sum_{n<p} n chi(n) = -p h(-p), checked separately
    nchi = []
    for p in primerange(7, 500):
        if p % 4 == 3:
            s = sum(n * legendre_symbol(n, p) for n in range(1, p))
            h = h_reduced_forms(-p)
            nchi.append({"p": p, "sum": s, "-p*h": -p * h, "ok": s == -p * h})
    out["nchi_all_ok"] = all(r["ok"] for r in nchi)
    out["nchi_n"] = len(nchi)
    out["nchi_first5"] = nchi[:5]

    # a worked example of the reduction h = chi(a)[S - main]
    ex = []
    for p in (7, 11, 23, 47, 1999 if 1999 % 4 == 3 else 1987):
        if p % 4 != 3:
            continue
        h = h_reduced_forms(-p)
        a = 1
        chi = legendre_symbol(a, p)
        rec = chi * (Fraction(S_exact(a, p)) - main_term(a, p))
        ex.append({"p": p, "h": h, "recovered": str(rec), "ok": Fraction(h) == rec})
    out["examples"] = ex

    print(json.dumps(out, indent=1)[:4000])
    with open("cn.json", "w") as f:
        json.dump(out, f, indent=1)
    return 0 if (out["fail2"] == 0 and out["fail3"] == 0 and out["h_mismatch"] == 0) else 1


if __name__ == "__main__":
    sys.exit(main())
