"""h289 held-out: H1 (P4 at larger q), H2 (P7 at a random Y near 1e11), H3 (P6 at that Y).

Run only after VERDICT_BEFORE_HELDOUT.txt was written and hashed.
"""
import json, math, random
from fractions import Fraction as Fr
from sympy import isprime, legendre_symbol

SEED = 20261227289
rng = random.Random(SEED)
res = {}

# ---- H1: P4's parity law at 1e4 < q < 1.1e4 ------------------------------------------
def S_full(a, q):
    return sum((a * t * t) // q for t in range(q))


def pred_parity(a, q):
    E1 = Fr(a * (q - 1) * (2 * q - 1), 6)
    E2 = Fr(q - 1, 2)
    assert E1.denominator == 1 and E2.denominator == 1
    return (1 + int(E1) + int(E2)) % 2


qs = [q for q in range(10001, 11000) if q % 4 == 3 and isprime(q)]
f = n = 0
chi_vals = set()
for q in qs:
    for a in (1, 2, 3, 5, 7, 11, 13, 17):
        if math.gcd(a, q) != 1:
            continue
        n += 1
        chi_vals.add(legendre_symbol(a, q))
        if S_full(a, q) % 2 != pred_parity(a, q):
            f += 1
res["H1"] = {"n_primes": len(qs), "n_tests": n, "failures": f,
             "chi_values_seen": sorted(int(v) for v in chi_vals)}

# ---- the held-out Y, drawn from the registered seed -----------------------------------
Yh = rng.randrange(10**11, 2 * 10**11)
while Yh % 10 == 0:
    Yh = rng.randrange(10**11, 2 * 10**11)
res["held_out_Y"] = Yh
A = math.isqrt(Yh)


def pieces_of(Y, nn, r):
    out = []
    a = math.isqrt(Y)
    for _ in range(nn):
        x0 = r.randrange(int(a * 0.55), a)
        out.append((x0, max(2, round((x0 ** 4 / Y) ** (1 / 3)))))
    return out


# ---- H2: P7 at the held-out Y ---------------------------------------------------------
def stats_for(Y, x0, l):
    a, q = Y, x0 ** 3
    big = (a * l * l) // q
    return [l & 1, big & 1, math.isqrt(big) & 1, (q % 8) & 1,
            (l * (a // q if q else 0)) & 1, ((a * l * l) // (2 * q)) & 1]


bits, S = [], [[] for _ in range(6)]
for x0, l in pieces_of(Yh, 400, rng):
    l = min(l, 4000)
    bits.append(sum(Yh // (x0 + t) for t in range(l)) & 1)
    for i, v in enumerate(stats_for(Yh, x0, l)):
        S[i].append(v)
nn = len(bits)
zs = []
for i in range(6):
    ag = sum(1 for j in range(nn) if bits[j] == S[i][j])
    zs.append(abs(ag - nn / 2) / math.sqrt(nn / 4))
nullmax = []
for _ in range(200):
    p = bits[:]
    rng.shuffle(p)
    m = 0.0
    for i in range(6):
        ag = sum(1 for j in range(nn) if p[j] == S[i][j])
        m = max(m, abs(ag - nn / 2) / math.sqrt(nn / 4))
    nullmax.append(m)
nullmax.sort()
res["H2"] = {"n": nn, "bit_mean": round(sum(bits) / nn, 4),
             "band": [round(0.5 - 2 * math.sqrt(0.25 / nn), 4),
                      round(0.5 + 2 * math.sqrt(0.25 / nn), 4)],
             "z": [round(z, 2) for z in zs], "max_z": round(max(zs), 2),
             "null_max_z_median": round(nullmax[100], 2),
             "null_max_z_p95": round(nullmax[190], 2)}


# ---- H3: P6 at the held-out Y ---------------------------------------------------------
def convergents(fr, cap=64):
    a, b = fr.numerator, fr.denominator
    h0, h1, k0, k1 = 0, 1, 1, 0
    out = []
    while b and len(out) < cap:
        qq = a // b
        a, b = b, a - qq * b
        h0, h1 = h1, qq * h1 + h0
        k0, k1 = k1, qq * k1 + k0
        out.append(Fr(h1, k1))
    return out


above = 0
ratios = []
for x0, l in pieces_of(Yh, 30, rng):
    al = Fr(Yh, x0 ** 3)
    L = min(l, 1200)
    qz = None
    for cv in convergents(al):
        if all((cv.numerator * t * t) // cv.denominator ==
               (al.numerator * t * t) // al.denominator for t in range(L + 1)):
            qz = cv.denominator
            break
    if qz is None:
        continue
    ratios.append(qz / l)
    above += (qz > l)
ratios.sort()
res["H3"] = {"n": len(ratios), "frac_above": round(above / len(ratios), 4),
             "min_ratio": round(ratios[0], 3),
             "median_ratio": round(ratios[len(ratios) // 2], 3)}

print(json.dumps(res, indent=1))
json.dump(res, open("heldout.json", "w"), indent=1)
