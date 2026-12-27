"""h289 piece-level: P6 (q_zero > l), P7 (route b: is piece parity cheap?), P8 (transpose).

Plus the coordinator's question: does section 335's modulus-inactivity argument give the
parity on a LARGER part of a piece?  The generalisation is the wrap-class decomposition;
its cost is measured here against the dual length of section 287's transpose.

Exact integers / Fractions throughout.
"""
import json, math, random
from fractions import Fraction as Fr

SEED = 20261227289


# ---------------------------------------------------------------- P6: q_zero vs l
def convergents(fr, cap=64):
    a, b = fr.numerator, fr.denominator
    h0, h1, k0, k1 = 0, 1, 1, 0
    res = []
    while b and len(res) < cap:
        qq = a // b
        a, b = b, a - qq * b
        h0, h1 = h1, qq * h1 + h0
        k0, k1 = k1, qq * k1 + k0
        res.append(Fr(h1, k1))
    return res


def q_zero(alpha, L):
    """Least convergent denominator q of alpha with floor((p/q)t^2) == floor(alpha t^2), t<=L."""
    for cv in convergents(alpha):
        ok = True
        for t in range(L + 1):
            if (cv.numerator * t * t) // cv.denominator != (alpha.numerator * t * t) // alpha.denominator:
                ok = False
                break
        if ok:
            return cv.denominator
    return None


def pieces_of(Y, n, rng):
    """n ladder pieces: x0 in the band below sqrt(Y), l = (x0^4/Y)^(1/3)."""
    A = math.isqrt(Y)
    out = []
    lo = max(4, int(A * 0.55))
    for _ in range(n):
        x0 = rng.randrange(lo, A)
        l = max(2, round((x0 ** 4 / Y) ** (1 / 3)))
        out.append((x0, l))
    return out


res = {}
rng = random.Random(SEED)
p6 = {}
for Y in (10**8, 10**10, 10**12):
    above = 0
    ratios = []
    for x0, l in pieces_of(Y, 30, rng):
        alpha = Fr(Y, x0 ** 3)
        qz = q_zero(alpha, min(l, 1200))
        if qz is None:
            continue
        ratios.append(Fr(qz, l))
        if qz > l:
            above += 1
    ratios.sort()
    p6[str(Y)] = {"n": len(ratios), "frac_above": round(above / len(ratios), 4),
                  "min_ratio": float(ratios[0]), "median_ratio": float(ratios[len(ratios) // 2])}
res["P6"] = p6


# ------------------------------------------- P7 / route (b): is the piece parity cheap?
def piece_sum(Y, x0, l):
    return sum(Y // (x0 + t) for t in range(l))


def stats_for(Y, x0, l):
    """The six polylog statistics registered in PREDICTION.txt, adapted to the real piece."""
    a, q = Y, x0 ** 3                       # alpha = a/q
    N = l
    big = (a * N * N) // q
    return [N & 1,
            big & 1,
            math.isqrt(big) & 1,
            (q % 8) & 1,
            (N * (a // q if q else 0)) & 1,
            ((a * N * N) // (2 * q)) & 1]


NSTAT = 6
p7 = {}
for Y in (10**8, 10**10, 10**12):
    bits, S = [], [[] for _ in range(NSTAT)]
    for x0, l in pieces_of(Y, 400, rng):
        l = min(l, 4000)
        b = piece_sum(Y, x0, l) & 1
        bits.append(b)
        for i, v in enumerate(stats_for(Y, x0, l)):
            S[i].append(v)
    n = len(bits)
    mean = sum(bits) / n
    # agreement z-score of each statistic with the parity bit
    zs = []
    for i in range(NSTAT):
        agree = sum(1 for j in range(n) if bits[j] == S[i][j])
        zs.append(abs(agree - n / 2) / math.sqrt(n / 4))
    # shuffled null, same statistics, 200 reshuffles -> max |z| distribution
    nullmax = []
    for _ in range(200):
        perm = bits[:]
        rng.shuffle(perm)
        m = 0.0
        for i in range(NSTAT):
            agree = sum(1 for j in range(n) if perm[j] == S[i][j])
            m = max(m, abs(agree - n / 2) / math.sqrt(n / 4))
        nullmax.append(m)
    nullmax.sort()
    p7[str(Y)] = {"n": n, "bit_mean": round(mean, 4),
                  "band": [round(0.5 - 2 * math.sqrt(0.25 / n), 4),
                           round(0.5 + 2 * math.sqrt(0.25 / n), 4)],
                  "z": [round(z, 2) for z in zs], "max_z": round(max(zs), 2),
                  "null_max_z_median": round(nullmax[100], 2),
                  "null_max_z_p95": round(nullmax[190], 2)}
res["P7"] = p7


# --------------- P8 / the inactivity question: wrap classes = dual length of the transpose
p8 = {}
for Y in (10**8, 10**10, 10**12, 10**14):
    A = math.isqrt(Y)
    rows = []
    for x0, l in pieces_of(Y, 12, rng):
        l = min(l, 3000)
        # wrap classes of the degree-2 model: w(t) = floor((t^2+c)/x0) is monotone in t,
        # so every class is an INTERVAL -- the generalisation of section 335's forced segment.
        c = Y - x0 * x0
        ws = {(t * t + c) // x0 for t in range(l)}
        dual = (Y * (l - 1) ** 2) // x0 ** 3          # section 287's dual length
        rows.append((len(ws), l, dual))
    nw = sorted(r[0] / r[1] for r in rows)
    p8[str(Y)] = {"n": len(rows),
                  "median_wrapclasses_over_l": round(nw[len(nw) // 2], 4),
                  "median_wrapclasses": sorted(r[0] for r in rows)[len(rows) // 2],
                  "median_l": sorted(r[1] for r in rows)[len(rows) // 2],
                  "frac_dual_ge_l": round(sum(1 for r in rows if r[2] >= r[1]) / len(rows), 3)}
res["P8"] = p8

print(json.dumps(res, indent=1))
json.dump(res, open("piece.json", "w"), indent=1)
