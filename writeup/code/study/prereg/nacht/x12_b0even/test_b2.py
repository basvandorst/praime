import json
import random
import sys
import time

sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x11_b0")
from gfq import Field

STOP = time.mktime(time.strptime("2026-12-17 11:33:00", "%Y-%m-%d %H:%M:%S")) - time.timezone


def predict(F, d, L):
    r = F.r
    m = d // 2
    cs = F.coeffs(L)
    if m % 2 == 0:
        return (-1) ** (r * m // 2)
    iv = F.inv[cs[d - 1]]
    u = F.mt[cs[d - 2]][F.mt[iv][iv]]
    return (-1) ** (r * (m - 1) // 2) * F.chi(u)


out = open(sys.argv[1], "w")
for d in (16, 18, 20):
    for r in (1, 2):
        F = Field(r)
        q = F.q
        seed = 2026121760 + 3 * r + (d - 16) // 2
        rng = random.Random(seed)
        for i in range(6):
            L = F.from_coeffs([rng.randrange(q) for _ in range(d - 1)] + [rng.randrange(1, q), 1])
            if time.time() > STOP:
                out.write(json.dumps({"q": q, "d": d, "seed": seed, "i": i, "status": "not run"}) + "\n")
                out.flush()
                continue
            t0 = time.time()
            c, a, R, F0 = F.chi_b0(L)
            p = predict(F, d, L)
            out.write(json.dumps({"q": q, "d": d, "seed": seed, "i": i, "a": a, "L": F.coeffs(L), "chi_b0": c, "pred": p, "match": c == p, "sec": round(time.time() - t0, 1)}) + "\n")
            out.flush()
