import numpy as np, math
H = 4_000_000
sieve = np.ones(H + 1, dtype=bool); sieve[:2] = False
for i in range(2, int(H**0.5) + 1):
    if sieve[i]: sieve[i*i::i] = False
primes = np.nonzero(sieve)[0]
C2 = 1.0
for p in primes[1:]:
    C2 *= 1 - 1.0 / (p - 1)**2
g = np.ones(H + 1)
for p in primes[1:]:
    g[p::p] *= (p - 1) / (p - 2)
S = 2 * C2 * g
S[1::2] = 0.0
S[0] = 0.0
cuts = [4000, 40000, 400000, 4000000]
print("all h: sum(S-1) vs -0.5 ln H")
for c in cuts:
    print(c, round(float(np.sum(S[1:c+1] - 1)), 4), round(-0.5 * math.log(c), 4))
for q in (3, 5, 7):
    Sq = S.copy()
    idx = np.arange(H + 1)
    div = idx % q == 0
    Sq[div] /= q / (q - 1)
    Sq[~div] /= 1 - 1.0 / (q - 1)**2
    print("q =", q, " slope predicted for v=0:", round(-(q - 1) / (2 * q), 4), "per ln H")
    for v in range(q):
        vals = [float(np.sum(Sq[1:c+1][(idx[1:c+1] % q) == v] - 1)) for c in cuts]
        slopes = [(vals[i+1] - vals[i]) / math.log(10) for i in range(3)]
        print("  v =", v, " sums:", [round(x, 3) for x in vals], " slope per ln H:", [round(s, 3) for s in slopes])
