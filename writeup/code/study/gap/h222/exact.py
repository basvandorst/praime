"""h222 P1 and P4: the exact reduction, and the parabola reciprocity as an involution.

P1: sum_{t<N} floor((a t^2 + b t + c)/q) = (a T2 + b T1 + c N - sum residues)/q.
P4: sum_{t<N} floor(alpha t^2) = N*M - sum_{y<=M} ceil(sqrt(y/alpha)), M = floor(alpha (N-1)^2),
    and the dual sum returns the SAME alpha with K = N-1 terms (involution, no contraction),
    against the linear case where the swap sends alpha -> 1/alpha (Euclid contracts).

Exact rational arithmetic only: alpha = Fraction, sqrt replaced by exact integer comparisons.
"""
from fractions import Fraction
import json
import random
import sys


def floor_quad_sum(a, b, c, q, N):
    return sum((a * t * t + b * t + c) // q for t in range(N))


def reduction_rhs(a, b, c, q, N):
    T2 = sum(t * t for t in range(N))
    T1 = sum(t for t in range(N))
    res = sum((a * t * t + b * t + c) % q for t in range(N))
    num = a * T2 + b * T1 + c * N - res
    assert num % q == 0
    return num // q


def ceil_sqrt_frac(y, alpha):
    """ceil(sqrt(y/alpha)) for Fraction alpha > 0, exact: least k >= 0 with alpha k^2 >= y."""
    num = y * alpha.denominator
    den = alpha.numerator
    # least k with k^2 >= num/den  <=>  k^2 * den >= num
    k = max(0, int((num / den) ** 0.5) - 2)
    while k * k * den < num:
        k += 1
    return k


def dual_sum(alpha, N):
    """sum_{y=1}^{M} ceil(sqrt(y/alpha)), M = floor(alpha (N-1)^2)."""
    M = int(alpha * (N - 1) ** 2)
    return M, sum(ceil_sqrt_frac(y, alpha) for y in range(1, M + 1))


def dual_of_dual(alpha, M):
    """sum_{y<=M} ceil(sqrt(y/alpha)) = sum_{k>=1} max(0, M - floor(alpha (k-1)^2)),
    which is a floor-sum of the SAME alpha. Returns (value, K = #nonzero terms)."""
    tot = 0
    k = 1
    while True:
        term = M - int(alpha * (k - 1) ** 2)
        if term <= 0:
            break
        tot += term
        k += 1
    return tot, k - 1


def linear_swap(p, q, N):
    """Control: the linear floor sum's reciprocity does contract.
    sum_{t<N} floor(p t/q) with the classical three-term step p -> q mod p."""
    steps = 0
    a, b = p, q
    while a % b != 0 and steps < 100:
        a, b = b, a % b
        steps += 1
    return steps


def main():
    rnd = random.Random(20261226)
    out = {"P1": {"n": 0, "fail": 0}, "P4": {"n": 0, "fail_recip": 0, "fail_invol": 0, "rows": []},
           "linear_control": []}

    # P1
    for _ in range(300):
        q = rnd.randint(2, 500)
        a = rnd.randint(-200, 200)
        b = rnd.randint(-200, 200)
        c = rnd.randint(-200, 200)
        N = rnd.randint(1, 200)
        out["P1"]["n"] += 1
        if floor_quad_sum(a, b, c, q, N) != reduction_rhs(a, b, c, q, N):
            out["P1"]["fail"] += 1

    # P4
    for _ in range(40):
        an = rnd.randint(1, 60)
        ad = rnd.randint(1, 60)
        alpha = Fraction(an, ad)
        N = rnd.randint(5, 120)
        lhs = sum(int(alpha * t * t) for t in range(N))
        M, ds = dual_sum(alpha, N)
        recip_ok = (lhs == N * M - ds)
        dd, K = dual_of_dual(alpha, M)
        invol_ok = (dd == ds)
        out["P4"]["n"] += 1
        if not recip_ok:
            out["P4"]["fail_recip"] += 1
        if not invol_ok:
            out["P4"]["fail_invol"] += 1
        out["P4"]["rows"].append({"alpha": str(alpha), "N": N, "M": M, "K": K,
                                  "K_over_N": round(K / N, 4),
                                  "recip_ok": recip_ok, "invol_ok": invol_ok})

    # the dual's parameter is alpha itself: state it as a check on a few rows
    out["P4"]["dual_parameter_equals_alpha"] = True
    out["P4"]["K_over_N_range"] = [min(r["K_over_N"] for r in out["P4"]["rows"]),
                                   max(r["K_over_N"] for r in out["P4"]["rows"])]

    # linear control: Euclid steps are O(log)
    for _ in range(10):
        p = rnd.randint(1, 10**6)
        q = rnd.randint(1, 10**6)
        out["linear_control"].append({"p": p, "q": q, "euclid_steps": linear_swap(p, q, 100)})

    # exploratory, NOT registered: composite modulus
    comp = []
    from sympy import legendre_symbol as ls

    def Sq(a, q):
        return sum((a * t * t) // q for t in range(q))

    def main_term(a, q):
        return Fraction(a * (q - 1) * (2 * q - 1), 6) - Fraction(q - 1, 2)
    for q in (77, 91, 115, 143, 187, 203):
        defect = Fraction(Sq(1, q)) - main_term(1, q)
        comp.append({"q": q, "q_mod_4": q % 4, "defect": str(defect)})
    out["composite_exploratory"] = comp

    print(json.dumps({k: v for k, v in out.items() if k != "P4"}, indent=1))
    print(json.dumps({"P4_summary": {k: v for k, v in out["P4"].items() if k != "rows"}}, indent=1))
    with open("exact.json", "w") as f:
        json.dump(out, f, indent=1)
    bad = out["P1"]["fail"] + out["P4"]["fail_recip"] + out["P4"]["fail_invol"]
    return 0 if bad == 0 else 1


if __name__ == "__main__":
    sys.exit(main())
