import json, math
from math import gcd, log, pi

N = "/home/bas/tien-experimenten/nacht"
FIXED = json.load(open(f"{N}/x24_consec_theory/out/los_constants_fixed.json"))
OLD = json.load(open(f"{N}/x21_consec2/data/los_constants.json"))
TWIN = 0.6601618158468696
TMAX = 260000

spf = list(range(TMAX + 1))
for i in range(2, int(TMAX ** 0.5) + 1):
    if spf[i] == i:
        for j in range(i * i, TMAX + 1, i):
            if spf[j] == j:
                spf[j] = i


def odd_prime_factors(t):
    out = set()
    while t > 1:
        p = spf[t]
        out.add(p)
        t //= p
    out.discard(2)
    return out


def s_pair(t, q):
    odd_q_primes = [p for p in range(3, q + 1) if q % p == 0 and all(p % d for d in range(2, p))]
    const = TWIN
    for p in odd_q_primes:
        const /= p * (p - 2) / (p - 1) ** 2
    if q % 2:
        if t % 2:
            return -1.0
        const *= 2
    for p in odd_prime_factors(t):
        if q % p:
            const *= (p - 1) / (p - 2)
    return const - 1


def phi(q):
    return sum(1 for a in range(1, q + 1) if gcd(a, q) == 1)


def smoothed(q, H):
    acc = [0.0] * q
    tmax = min(TMAX, int(32 * H))
    for t in range(1, tmax + 1):
        acc[t % q] += s_pair(t, q) * math.exp(-t / H)
    return acc


def s0c_zero(q):
    f = phi(q)
    ps = [p for p in range(2, q + 1) if q % p == 0 and all(p % d for d in range(2, p))]
    return f / (2 * q) * log(q / (2 * pi)) - f / (2 * q) * sum(log(p) / (p - 1) for p in ps) + 0.5


def B(q, v):
    v = v % q or q
    return 0.5 - v / q


def eps(q, a, b):
    h0 = (b - a) % q or q
    return sum(1 for t in range(1, h0) if gcd(t + a, q) == 1) - phi(q) * h0 / q


def c2_from(q, S):
    f = phi(q)
    units = [a for a in range(q) if gcd(a, q) == 1]
    out = {}
    for a in units:
        for b in units:
            v = (b - a) % q
            x = -eps(q, a, b) / f + S[v] + B(q, v) - 1 / (2 * f)
            x -= sum(S[w] for w in range(q) if gcd(w + a, q) == 1) / f
            x -= sum(S[w] for w in range(q) if gcd(w - b, q) == 1) / f
            x += sum(S[(v2 - v1) % q] for v1 in units for v2 in units) / f ** 2
            out[f"{a},{b}"] = q * x
    return out


for q in (3, 7):
    f = phi(q)
    print(f"q={q}: S0c(q,v) for v != 0 by direct smoothed sums sum_(t=v mod q) s(t) exp(-t/H); v = 0 checked after removing -(phi/2q) log H")
    for H in (2000, 4000, 8000):
        acc = smoothed(q, H)
        zero = acc[0] + f / (2 * q) * log(H)
        print(f"  H={H}: v=0 {zero:+.5f} (closed form {s0c_zero(q):+.5f}) | " + " ".join(f"v={v}: {acc[v]:+.5f}" for v in range(1, q)))
    print("  fixed (X24): " + " ".join(f"v={v}: {FIXED[str(q)]['S0c'][str(v)]:+.5f}" for v in range(q)))
    print("  old (X20):   " + " ".join(f"v={v}: {OLD[str(q)]['S0c'][str(v)]:+.5f}" for v in range(q)))
    acc = smoothed(q, 8000)
    S = {0: s0c_zero(q)}
    S.update({v: acc[v] for v in range(1, q)})
    mine = c2_from(q, S)
    dfix = max(abs(mine[k] - FIXED[str(q)]["c2"][k]) for k in mine)
    dold = max(abs(mine[k] - OLD[str(q)]["c2"][k]) for k in mine)
    print(f"  c2 from direct sums (H=8000): max |mine - fixed| = {dfix:.4f}, max |mine - old| = {dold:.4f}")
    if q == 7:
        print("  c2(7;a,b) from direct sums: " + " ".join(f"({k}) {v:+.3f}" for k, v in mine.items() if k[0] in "14"))
