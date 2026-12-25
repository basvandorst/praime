"""Second check: J(r) by the other side of the duality (sum over the window of the number of degree-L divisors),
with an independent GF(2^r) implementation (shift-and-reduce multiplication, no tables), r <= 3."""
import itertools, json, sys

IRRED = {1: 0b11, 2: 0b111, 3: 0b1011}


def gmul(a, b, r):
    mod = IRRED[r]; res = 0
    while b:
        if b & 1: res ^= a
        b >>= 1; a <<= 1
        if a >> r: a ^= mod
    return res


def pmul(A, B, r):
    out = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                out[i + j] ^= gmul(a, b, r)
    return out


def J_direct(G, L, k, r):
    """sum over R (deg < k, coefficients in F_{2^r}) of #{(C, Q) monic deg L, n-L : C Q = G + R}."""
    n = len(G) - 1; Q = 1 << r
    window = set()
    for R in itertools.product(range(Q), repeat=k):
        g = list(G)
        for i in range(k):
            g[i] ^= R[i]
        window.add(tuple(g))
    count = 0
    for Cc in itertools.product(range(Q), repeat=L):
        C = list(Cc) + [1]
        for Qc in itertools.product(range(Q), repeat=n - L):
            Qp = list(Qc) + [1]
            if tuple(pmul(C, Qp, r)) in window:
                count += 1
    return count


res = json.load(open("results.json"))
bad = 0; tot = 0
for key, lst in res.items():
    n, k, L = map(int, key.split(","))
    if n > 6:
        continue
    for item in lst[:4]:
        G = [int(ch) for ch in item["G"]]
        for r in (1, 2, 3):
            if (1 << (r * n)) > 1 << 18:
                continue
            if r - 1 >= len(item["J"]):
                continue
            d = J_direct(G, L, k, r)
            tot += 1
            if d != item["J"][r - 1]:
                bad += 1
                print("MISMATCH", key, item["G"], r, d, item["J"][r - 1])
print(f"direct (C,Q)-enumeration vs table: {tot} values compared, {bad} mismatches")
