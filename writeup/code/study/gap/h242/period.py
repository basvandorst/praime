"""h242, EXPLORATORY (not registered, added after the verdict): how many harmonics does the
FULL-PERIOD sum need?  There the answer is the class number, so this measures the harmonic
cost of h(-q) itself."""
import json
import numpy as np
from sympy import primerange

rows = []
for q in [p for p in primerange(2000, 60000) if p % 4 == 3][::1]:
    if q not in (2003, 4003, 8011, 16007, 32003, 48017, 59999) and not (
            2000 < q < 2100 or 7900 < q < 8100 or 31900 < q < 32100):
        continue
    t = np.arange(q, dtype=np.int64)
    r = (t * t) % q
    T = (np.sum(np.where(r == 0, 0, q - 2 * r)) / (2.0 * q))
    acc = np.zeros(q)
    M = None
    for m in range(1, 1201):
        acc += np.sin(2 * np.pi * ((m * r) % q) / q) / (np.pi * m)
        if abs(T - acc.sum()) < 0.5:
            if M is None:
                M = m
        else:
            M = None
        if M is not None and m >= min(4 * M, 1200):
            break
    rows.append({"q": q, "least_M": M, "sqrt_q": round(q ** 0.5, 1),
                 "M_over_sqrtq": None if M is None else round(M / q ** 0.5, 3)})
    if len(rows) >= 12:
        break
ok = [r for r in rows if r["least_M"]]
out = {"rows": rows,
       "fitted_exponent": None if len(ok) < 3 else round(float(np.polyfit(
           np.log([r["q"] for r in ok]), np.log([r["least_M"] for r in ok]), 1)[0]), 4)}
print(json.dumps(out, indent=1))
json.dump(out, open("period.json", "w"), indent=1)
