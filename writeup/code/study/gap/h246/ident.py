"""P1: re-verify Prop 7 (section 265) with my own reduced-form class numbers.
h(-p) = chi(a) [ S(a,p) - a(p-1)(2p-1)/6 + (p-1)/2 ],  p = 3 mod 4 prime, gcd(a,p)=1.
Exact integers only.  h computed by counting reduced binary quadratic forms -- no
character sum and no floor sum, so the test is independent of the algebra it tests.
"""
import json, sys
from sympy import primerange, jacobi_symbol


def h_reduced_forms(D):
    """Class number of the imaginary quadratic order of discriminant D < 0,
    by counting reduced forms (a,b,c): b^2-4ac=D, |b|<=a<=c, b>=0 if a==b or a==c."""
    assert D < 0 and D % 4 in (0, 1)
    n = 0
    b = D % 2                      # b has the parity of D
    while b * b <= abs(D) / 3.0:
        m = (b * b - D) // 4       # = a*c > 0
        a = max(b, 1)
        while a * a <= m:
            if m % a == 0:
                c = m // a
                if b <= a <= c:
                    n += 1 if (b == 0 or a == b or a == c) else 2
            a += 1
        b += 2
    return n


def S(a, p):
    return sum((a * t * t) // p for t in range(p))


def run(lo, hi, a_list):
    out, fails = [], 0
    for p in primerange(lo, hi):
        if p % 4 != 3 or p == 3:
            continue
        h = h_reduced_forms(-p)
        for a in a_list:
            if a % p == 0:
                continue
            chi = jacobi_symbol(a, p)
            rhs = chi * (S(a, p) - a * (p - 1) * (2 * p - 1) // 6 + (p - 1) // 2)
            ok = (rhs == h)
            if not ok:
                fails += 1
                out.append((p, a, h, rhs))
    return fails, out


if __name__ == "__main__":
    res = {}
    for name, (lo, hi) in {"scale_1e3": (990, 1100), "scale_1e4": (9990, 10100)}.items():
        f, bad = run(lo, hi, [1, 2, 3, 5])
        # count the pairs actually tested
        n = 0
        for p in primerange(lo, hi):
            if p % 4 == 3 and p != 3:
                n += sum(1 for a in [1, 2, 3, 5] if a % p)
        res[name] = {"pairs": n, "failures": f, "bad": bad[:5]}
        print(name, res[name])
    # one worked value at each scale
    for p in (1091, 10091):
        if p % 4 == 3:
            res[f"worked_{p}"] = {"S1": S(1, p), "h": h_reduced_forms(-p)}
            print(p, res[f"worked_{p}"])
    json.dump(res, open("ident.json", "w"), indent=1)
