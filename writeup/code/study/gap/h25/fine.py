"""Fine distribution of r_v/p^(1/3) near 0 for interior vertices; compare with t/c' (exact expectation) and 2t/c (triangular)."""
import sys, json
from math import log
import numpy as np, gmpy2
for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
    d = np.load(f"verts_{x0}.npz"); a, r = d["a"][1:-1], d["r"][1:-1]
    p = int(gmpy2.next_prime(x0)); p13 = p ** (1 / 3); rn = r / p13
    A = int(d["a"][-1]); z = int(d["a"][0]) - 1; cp = len(a) / (p13 * log(A / z)); c = 3 * rn.mean()
    out = dict(x0=x0, cprime=round(cp, 3), c=round(c, 3))
    for t in (0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.4):
        f = float((rn <= t).mean()); out[f"t{t}"] = dict(frac=round(f, 5), over_t_cprime=round(f / (t / cp), 3), over_tri=round(f / ((2 * t / c) * (1 - t / (2 * c))), 3))
    print(json.dumps(out))
