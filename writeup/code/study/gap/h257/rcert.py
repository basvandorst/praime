#!/usr/bin/env python3
"""Control: the certificate measurement on RANDOM Y, not Y = 10^k."""
import math, random, json
import numpy as np
from mine import cells, shell_mask, certify_block
random.seed(331)
out = {}
for e in (8, 10, 12):
    agg = {}
    ell_max_cert = 0
    for _ in range(6):
        Y = random.randrange(10 ** e, 10 ** (e + 1) // 3)
        A = math.isqrt(Y); z = math.ceil(Y ** (1 / 3))
        while z ** 3 < Y: z += 1
        h = math.ceil(math.log(Y))
        cs = cells(Y, z, A)
        _, mask = shell_mask(Y, z + 1, A, h); off = z + 1
        for B in (1, 2, 3, 4):
            emp = cert = fp = 0
            for i in range(0, len(cs) - B + 1, B):
                x0 = cs[i][0]; T = cs[i + B - 1][0] + cs[i + B - 1][1] - x0
                if x0 + T - 1 > A: continue
                isempty = not bool(mask[x0 - off: x0 - off + T].any())
                ok = certify_block(Y, x0, T, h)
                if isempty:
                    emp += 1
                    if ok:
                        cert += 1
                        if B == 1 and T > ell_max_cert: ell_max_cert = T
                elif ok: fp += 1
            a = agg.setdefault(B, [0, 0, 0]); a[0] += emp; a[1] += cert; a[2] += fp
    out["1e%d" % e] = {str(B): {"empty": v[0], "certified": v[1], "false_pos": v[2],
                                "frac": v[1] / v[0] if v[0] else None}
                       for B, v in agg.items()}
    out["1e%d" % e]["max_ell_certified_B1"] = ell_max_cert
    print("Y~1e%d (6 random):  " % e + "  ".join(
        "B=%d %.4f (%d/%d, fp=%d)" % (B, v[1] / v[0] if v[0] else 0, v[1], v[0], v[2])
        for B, v in sorted(agg.items())) + "   max ell certified at B=1: %d" % ell_max_cert)
json.dump(out, open("rcert.json", "w"), indent=1)
