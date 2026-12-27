"""h242 held-out: P1 at larger primes, and the tail-error law |T - psi_M| ~ l/M."""
import json
import numpy as np
from fractions import Fraction
from sympy import primerange, nextprime
from ident import class_number_forms, H, floor_sum_period

out = {}
bad, n = [], 0
for q in primerange(10000, 20000):
    if q % 4 != 3:
        continue
    n += 1
    if class_number_forms(q) != H(q):
        bad.append(q)
out["P1_heldout"] = {"primes_tested": n, "failures": len(bad), "bad": bad[:5],
                     "example": {str(q): [floor_sum_period(q), str(H(q)), class_number_forms(q)]
                                 for q in (10007 if False else 10039, 19991)}}

# tail-error law at fixed M
Q = int(nextprime(10**7))
rng = np.random.default_rng(7)
rows = []
for l in (3000, 10000, 30000, 100000):
    errs = []
    for _ in range(4):
        a = int(rng.integers(1, Q))
        t = np.arange(1, l + 1, dtype=np.int64)
        r = (a % Q) * (t * t % Q) % Q
        T = float(Fraction(int(np.sum(np.where(r == 0, 0, Q - 2 * r))), 2 * Q))
        acc = np.zeros(l)
        for m in range(1, 201):
            acc += np.sin(2 * np.pi * ((m * r) % Q) / Q) / (np.pi * m)
        errs.append(abs(T - float(acc.sum())))
    rows.append((l, float(np.median(errs))))
ls = [r[0] for r in rows]
es = [r[1] for r in rows]
out["tail_law"] = {"l": ls, "median_abs_err_at_M200": es,
                   "fitted_exponent": round(float(np.polyfit(np.log(ls), np.log(es), 1)[0]), 4),
                   "err_over_l_times_M": [round(e * 200 / l, 4) for l, e in rows]}
print(json.dumps(out, indent=1))
json.dump(out, open("heldout.json", "w"), indent=1)
