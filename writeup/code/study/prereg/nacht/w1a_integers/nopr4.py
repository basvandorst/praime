import math
from lfun import characters, primitive_data
from predict import match_primitive
from predict4 import H0, MMAX, gint_table

hs = [m * H0 for m in range(MMAX + 1)]
G = {a: gint_table(a, hs) for a in (0, 1)}
prims = primitive_data(60)
R = {}
for p in prims:
    L1 = p['dL1'] / p['L1']
    R[(p['q'], p['idx'])] = [math.exp(-h / 2) * (math.log(p['q'] / math.pi) + L1.conjugate() + math.exp(h) * L1) + G[p['parity']][m] for m, h in enumerate(hs)]
print("# SF prediction with the prime sum dropped")
for d in range(3, 61):
    phi = sum(1 for n in range(1, d + 1) if math.gcd(n, d) == 1)
    sf = [0.0] * (MMAX + 1)
    for row in characters(d):
        if all(abs(row[n] - 1) < 1e-9 for n in range(1, d) if math.gcd(n, d) == 1):
            continue
        p = match_primitive(row, d, prims)
        for m in range(MMAX + 1):
            sf[m] += (2 * p['S'] - 2 * R[(p['q'], p['idx'])][m].real) / phi
    print(d, " ".join(f"{v:.6f}" for v in sf))
