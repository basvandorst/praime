import json
import random
import sys
from gfq import Field


def jacobi2(d):
    return 1 if d % 8 in (1, 7) else -1


def draw(F, rng, cls):
    q = F.q
    if cls == 1:
        d = rng.choice(range(3, 16, 2))
        return d, F.from_coeffs([rng.randrange(q) for _ in range(d)] + [1])
    if cls == 2:
        d = rng.choice(range(4, 15, 2))
        return d, F.from_coeffs([rng.randrange(q) for _ in range(d - 1)] + [rng.randrange(1, q), 1])
    if cls == 3:
        d = rng.choice(range(4, 15, 2))
        G = F.from_coeffs([rng.randrange(q) for _ in range(d // 2)] + [1])
        return d, F.add(F.sq(G), F.mono(rng.randrange(1, q), 1))
    while True:
        d = rng.choice(range(4, 15, 2))
        L = F.from_coeffs([rng.randrange(q) for _ in range(d - 1)] + [0, 1])
        if F.deg(F.psqrt(F.deriv(L))) > 0:
            return d, L


def predict(F, cls, d, L):
    r = F.r
    if cls == 1:
        return jacobi2(d) ** r
    if cls == 2:
        m = d // 2
        cs = F.coeffs(L)
        if m % 2 == 0:
            return (-1) ** (r * m // 2)
        iv = F.inv[cs[d - 1]]
        u = F.mt[cs[d - 2]][F.mt[iv][iv]]
        return (-1) ** (r * (m - 1) // 2) * F.chi(u)
    if cls == 3:
        return F.lam(L)
    return None


out = open(sys.argv[1], "w")
summary = {}
for r in (1, 2, 3):
    F = Field(r)
    for cls in (1, 2, 3, 4):
        seed = 2026121700 + 10 * r + cls
        rng = random.Random(seed)
        ok = 0
        tally = {}
        for _ in range(30):
            d, L = draw(F, rng, cls)
            c, a, R, F0 = F.chi_b0(L)
            p = predict(F, cls, d, L)
            if p is not None and p == c:
                ok += 1
            tally[c] = tally.get(c, 0) + 1
            out.write(json.dumps({"q": F.q, "cls": cls, "seed": seed, "d": d, "a": a, "L": F.coeffs(L), "R": F.coeffs(R), "chi_b0": c, "pred": p}) + "\n")
        summary[(F.q, cls)] = (ok, tally)
        print(F.q, "ABCD"[cls - 1], seed, "match", ok, "/30" if cls < 4 else "(no prediction)", "chi_b0 tally", tally, flush=True)
