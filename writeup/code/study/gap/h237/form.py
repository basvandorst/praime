"""h237 R1: the identification of idea 10 is exact, in integer arithmetic.

With n = floor(Y/x^2), q = k, j = nearest integer to q beta' and a = q n + j:
      q Y - a x^2  =  q (Y mod x^2) - j x^2  =  x^2 (q beta'_x - j),
so |q Y - a x^2| / x^2 = ||q beta'_x|| exactly when j is the nearest integer.  Checked as integers.
"""
import json
import random
from fractions import Fraction

random.seed(20261227)
N = 100000
f_id = 0
f_norm = 0
ex = []
for _ in range(N):
    e = random.choice([8, 9, 10, 11, 12])
    Y = random.randrange(10 ** e, 2 * 10 ** e)
    X = int(Y ** 0.5 / 2)
    x = random.randrange(X + 1, 2 * X + 1)
    k = random.randrange(1, 200)
    x2 = x * x
    n = Y // x2
    r = Y % x2                      # x^2 beta'
    # j = nearest integer to k beta' = k r / x^2
    j = (2 * k * r + x2) // (2 * x2)
    a = k * n + j
    lhs = k * Y - a * x2
    rhs = k * r - j * x2            # = x^2 (k beta' - j)
    if lhs != rhs:
        f_id += 1
        if len(ex) < 5:
            ex.append(("id", Y, x, k))
    # ||k beta'|| as an exact rational, against |lhs|/x^2
    t = Fraction(k * r, x2)
    nb = min(t - t.__floor__(), t.__ceil__() - t)
    if nb != Fraction(abs(lhs), x2):
        f_norm += 1
        if len(ex) < 5:
            ex.append(("norm", Y, x, k))

out = {"n_trials": N, "fail_identity": f_id, "fail_norm": f_norm, "examples": ex}
print(json.dumps(out))
json.dump(out, open("form.json", "w"), indent=1)
