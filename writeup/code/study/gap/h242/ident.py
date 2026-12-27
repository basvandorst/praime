"""h242 / idea 17, part 1: the exact degree-2 floor sum over a full period IS a class number.

Everything here is exact integer arithmetic.  h(-D) is computed by COUNTING REDUCED BINARY
QUADRATIC FORMS of discriminant -D -- no character sum, no floor sum -- so the identity test
is independent of the algebra it is testing.
"""
import json
from fractions import Fraction
from sympy import isprime, primerange, factorint


def class_number_forms(D):
    """h(-D) by counting reduced forms (a,b,c), b^2-4ac = -D, -a < b <= a <= c, b >= 0 if a == c."""
    h = 0
    a = 1
    while 3 * a * a <= D:
        for b in range(-a + 1, a + 1):
            if (b * b + D) % (4 * a):
                continue
            c = (b * b + D) // (4 * a)
            if c < a:
                continue
            if a == c and b < 0:
                continue
            h += 1
        a += 1
    return h


def floor_sum_period(q):
    """F(q) = sum_{t=0}^{q-1} floor(t^2/q), exact."""
    return sum((t * t) // q for t in range(q))


def H(q):
    """H(q) = F(q) + (q-1)/2 - (q-1)(2q-1)/6  -- predicted to equal h(-q) for q = 3 mod 4 prime."""
    num = 6 * floor_sum_period(q) + 3 * (q - 1) - (q - 1) * (2 * q - 1)
    return Fraction(num, 6)


out = {}

# --- P1: primes 3 mod 4 up to 2000 -----------------------------------------
bad, n1 = [], 0
for q in primerange(7, 2001):
    if q % 4 != 3:
        continue
    n1 += 1
    hv, Hv = class_number_forms(q), H(q)
    if hv != Hv:
        bad.append((q, hv, Hv))
out["P1"] = {"primes_tested": n1, "failures": len(bad), "first_bad": bad[:5]}

# --- P2: primes 1 mod 4 (expected to fail) ---------------------------------
mism, n2 = 0, 0
for q in primerange(5, 2001):
    if q % 4 != 1:
        continue
    n2 += 1
    if class_number_forms(q) != H(q):
        mism += 1
out["P2"] = {"primes_tested": n2, "mismatches": mism, "frac": mism / n2}

# --- P3: composites --------------------------------------------------------
comp = []
for q in range(9, 2001, 2):
    if isprime(q):
        continue
    if q % 4 != 3:
        continue
    f = factorint(q)
    squarefree = all(e == 1 for e in f.values())
    comp.append({"q": q, "H": H(q), "h": class_number_forms(q),
                 "omega": len(f), "squarefree": squarefree,
                 "divisor_h": {d: class_number_forms(d) for d in sorted(set(
                     [q] + [p for p in f])) if d % 4 == 3 and d > 3}})
out["P3"] = {"composites_tested": len(comp),
             "H_nonneg_int": all(c["H"] >= 0 and c["H"].denominator == 1 for c in comp),
             "H_nonintegral": [c["q"] for c in comp if c["H"].denominator != 1][:12],
             "H_ne_h": sum(1 for c in comp if c["H"] != c["h"]),
             "sample": comp[:12]}

# also: is H(q) >= 0 for EVERY odd q (incl. 1 mod 4)?
odd = [(q, H(q)) for q in range(3, 2001, 2)]
out["P3_allodd_nonneg"] = all(v >= 0 for _, v in odd)
out["P3_allodd_integral"] = all(v.denominator == 1 for _, v in odd)
out["P3_nonintegral_q"] = [q for q, v in odd if v.denominator != 1][:20]
out["P3_nonintegral_count"] = sum(1 for _, v in odd if v.denominator != 1)

# --- the small worked examples, for the write-up ---------------------------
out["examples"] = {str(q): {"F": floor_sum_period(q), "H": H(q),
                            "h_forms": class_number_forms(q)}
                   for q in (7, 11, 19, 23, 31, 47, 71, 199, 1999)}

print(json.dumps(out, indent=1, default=str)[:4000])
json.dump(out, open("ident.json", "w"), indent=1, default=str)
