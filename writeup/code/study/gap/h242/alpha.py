"""h242 / idea 17, part 2: is there a descent at degree 2?

(a) P4: alphabet of first and second differences of floor(alpha t^2)  -- exact integers.
(b) P5: least number M of harmonics for which the rounded Fourier truncation is exact.
(c) P6: near-divisor blow-up of M.

All fractional parts are exact rationals r/q computed in integers; no float enters a floor.
"""
import json
import numpy as np
from fractions import Fraction
from sympy import nextprime

rng = np.random.default_rng(20261227)
Q = int(nextprime(10**6))          # denominator; alpha = a/Q
out = {}


def alphabet(a, q, l):
    t = np.arange(l + 1, dtype=np.int64)
    f = (a * t * t) // q                      # exact floor(alpha t^2)
    d1 = np.diff(f)
    d2 = np.diff(d1)
    return len(np.unique(d1)), len(np.unique(d2)), sorted(np.unique(d2).tolist())[:8]


# --- P4 --------------------------------------------------------------------
p4 = []
for _ in range(100):
    a = int(rng.integers(1, Q))
    row = {"a": a}
    for l in (100, 300, 1000, 3000, 10000):
        n1, n2, vals = alphabet(a, Q, l)
        row[str(l)] = {"n_first": n1, "n_second": n2, "second_vals": vals}
    p4.append(row)
ls = [100, 300, 1000, 3000, 10000]
n1m = [float(np.median([r[str(l)]["n_first"] for r in p4])) for l in ls]
n2max = [int(max(r[str(l)]["n_second"] for r in p4)) for l in ls]
slope = float(np.polyfit(np.log(ls), np.log(n1m), 1)[0])
out["P4"] = {"l": ls, "median_n_first": n1m, "fitted_exponent_first": round(slope, 4),
             "max_n_second": n2max,
             "n_second_distribution": {str(k): int(sum(1 for r in p4 for l in ls
                                                       if r[str(l)]["n_second"] == k))
                                       for k in range(1, 8)}}


# --- P5 / P6 ---------------------------------------------------------------
def least_M(a, q, l, Mcap=4000):
    """Least M with |T - psi_M| < 1/2 and staying below up to min(4M, Mcap)."""
    t = np.arange(1, l + 1, dtype=np.int64)
    r = (a * t * t) % q                                   # exact numerators
    # exact T = sum psi(alpha t^2),  psi(x) = 1/2 - {x} for x not an integer, 0 at integers
    num = int(np.sum(np.where(r == 0, 0, q - 2 * r)))      # 2q*(1/2-{x}) = q-2r
    T = Fraction(num, 2 * q)
    x = r / q
    acc = np.zeros(l)
    good_from = None
    for m in range(1, Mcap + 1):
        acc += np.sin(2 * np.pi * ((m * r) % q) / q) / (np.pi * m)
        err = abs(float(T) - float(acc.sum()))
        if err < 0.5:
            if good_from is None:
                good_from = m
            elif m >= min(4 * good_from, Mcap):
                return good_from, float(T), err
        else:
            good_from = None
    return None, float(T), None


p5 = {}
for l in (100, 300, 1000, 3000, 10000):
    Ms = []
    for _ in range(8):
        a = int(rng.integers(1, Q))
        M, T, e = least_M(a, Q, l)
        Ms.append(M)
    p5[str(l)] = {"M": Ms, "median": float(np.median([m for m in Ms if m])),
                  "none": sum(1 for m in Ms if m is None)}
ls5 = [100, 300, 1000, 3000, 10000]
med = [p5[str(l)]["median"] for l in ls5]
out["P5"] = {"l": ls5, "median_M": med,
             "fitted_exponent": round(float(np.polyfit(np.log(ls5), np.log(med), 1)[0]), 4),
             "detail": p5}

# P6: alpha within 1/l of a rational with denominator <= 10
p6 = {}
for l in (1000, 3000):
    near, rand = [], []
    for den in (2, 3, 5, 7, 10):
        a = (Q // den) + max(1, Q // (den * l))
        M, _, _ = least_M(int(a), Q, l)
        near.append(M)
    for _ in range(6):
        M, _, _ = least_M(int(rng.integers(1, Q)), Q, l)
        rand.append(M)
    p6[str(l)] = {"near_M": near, "random_M": rand,
                  "ratio": (float(np.median([m for m in near if m]))
                            / float(np.median([m for m in rand if m])))}
out["P6"] = p6

print(json.dumps(out, indent=1)[:3000])
json.dump(out, open("alpha.json", "w"), indent=1)
