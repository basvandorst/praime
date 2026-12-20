import json
from dirichlet import class_counts
from dirm import Modulus
ns = [31, 33]
out = {"window10": {}, "fold": {}}
worst = 0
res, _ = class_counts(10, ns)
for n in ns:
    d = {}
    for u, v in res[n].items():
        worst = max(worst, abs(v.imag), abs(v.real - round(v.real))); d[u] = round(v.real)
    out["window10"][n] = d
for k in (3, 5, 7, 9):
    Mo = Modulus((1 << k) | 1)
    r = Mo.class_counts(ns)
    out["fold"][k] = {}
    for n in ns:
        d = {}
        for u, v in r[n].items():
            worst = max(worst, abs(v.imag), abs(v.real - round(v.real))); d[u] = round(v.real)
        out["fold"][k][n] = d
out["worst_rounding"] = worst
json.dump(out, open("pred_laws2.json", "w"), sort_keys=True)
print("worst rounding %.2e" % worst, {n: sum(out["window10"][n].values()) for n in ns})
