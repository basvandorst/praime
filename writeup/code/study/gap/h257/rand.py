#!/usr/bin/env python3
"""Is #S = h*(ln(A/z) - 1) a law, or an artefact of Y = 10^k?  Random Y, exact."""
import math, random, json
import numpy as np
from mine import shell_mask
random.seed(33)
out = {}
for e in (8, 10, 12):
    rs = []
    for _ in range(12):
        Y = random.randrange(10 ** e, 10 ** (e + 1) // 3)
        A = math.isqrt(Y); z = math.ceil(Y ** (1 / 3))
        while z ** 3 < Y: z += 1
        h = math.ceil(math.log(Y))
        _, m = shell_mask(Y, z + 1, A, h)
        rs.append((int(m.sum()), h * math.log(A / z), h))
    n = np.array([r[0] for r in rs]); sp = np.array([r[1] for r in rs])
    hh = np.array([r[2] for r in rs], dtype=float)
    c = (sp - n) / hh                       # #S = h(ln(A/z) - c)
    out["1e%d" % e] = {"ratio_mean": float((n / sp).mean()),
                       "c_mean": float(c.mean()), "c_sd": float(c.std(ddof=1)),
                       "n": n.tolist()}
    print("Y~1e%d (12 random): ratio to h*ln(A/z) = %.3f   implied c = %.3f +- %.3f"
          % (e, (n / sp).mean(), c.mean(), c.std(ddof=1) / math.sqrt(12)))
json.dump(out, open("rand.json", "w"), indent=1)
