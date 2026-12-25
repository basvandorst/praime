#!/usr/bin/env python3
"""gapH21 Part 2: structure of F(p) = #{a in (h, A] : (-p) mod a in [1, h]} mod 2.
Brute force on p in [P0, P0 + L), h = 20, band (h, A] with A = floor(sqrt(P0)) fixed
(the boundary rows between sqrt(P0) and sqrt(P0 + L) are excluded on purpose; stated).
Also checks: (i) the residue identity for the window pair count (Part 1a), on random windows;
(ii) the derivative identity F(p+1) - F(p) = d_band(p+1) + d_band(p+h+1) mod 2;
(iii) autocorrelation, spectrum, equidistribution, drift of F and of G(y) = D_band(y) mod 2.
"""
import numpy as np, sys, json, math, random

P0, L, h = 10**6, 10**5, 20
A = math.isqrt(P0)
rng = np.random.default_rng(1)

# ---- N(p) for all p in the range: N(p) = #{a in (h, A]: (-p) mod a in [1, h]}
N = np.zeros(L, dtype=np.int32)
p = np.arange(P0, P0 + L, dtype=np.int64)
for a in range(h + 1, A + 1):
    r = (-p) % a
    N += ((r >= 1) & (r <= h)).astype(np.int32)
F = N & 1
print("mean nonzero rows per p:", N.mean(), " predicted h*ln(A/h) =", h * math.log(A / h))
print("P(F=1) =", F.mean(), " (std err %.4f)" % (0.5 / math.sqrt(L)))

# ---- (ii) derivative identity with d_band(n) = #{a in (h, A] : a | n}
def d_band(n):
    c = 0
    for a in range(h + 1, A + 1):
        if n % a == 0:
            c += 1
    return c
bad = 0
for i in rng.integers(0, L - 1, 400):
    lhs = (F[i + 1] - F[i]) % 2
    rhs = (d_band(P0 + i + 1) + d_band(P0 + i + h + 1)) % 2
    bad += (lhs != rhs)
print("derivative identity failures (400 trials):", bad)

# ---- (i) residue identity for the pair count of a window, random p, h, 300 trials
def pair_count_brute(p, h):
    c = 0
    for n in range(p + 1, p + h + 1):
        for a in range(1, math.isqrt(n) + 1):
            if n % a == 0 and a * a < n:
                c += 1
    return c
def pair_count_residues(p, h):
    # #{a<b: ab in W} = sum_{a <= isqrt(p)} floor((r_a + h)/a) + boundary rows - squares in W
    s = 0
    Ap = math.isqrt(p)
    for a in range(1, Ap + 1):
        s += ((p % a) + h) // a
    for a in range(Ap + 1, math.isqrt(p + h) + 1):      # rows with floor(p/a) < a
        s += (p + h) // a - a + 1
    sq = math.isqrt(p + h) - math.isqrt(p)
    return s - sq
bad = 0
for _ in range(300):
    pp = random.randint(10**4, 10**6); hh = random.randint(1, 60)
    bad += pair_count_brute(pp, hh) != pair_count_residues(pp, hh)
print("pair-count residue identity failures (300 trials):", bad)

# ---- (iii) statistics of F
Fc = F.astype(float) - F.mean()
def acf(x, lags):
    v = (x * x).mean()
    return [float((x[:-k] * x[k:]).mean() / v) for k in lags]
lags = [1, 2, 3, 4, 5, 6, 10, 12, 20, 21, 30, 60, 100, 420, 1000]
ac = acf(Fc, lags)
print("ACF of F at lags", lags)
print("   ", ["%.4f" % v for v in ac], " (noise level %.4f)" % (1 / math.sqrt(L)))
# periodicity test: mean of F by residue class mod q
for q in [2, 3, 4, 5, 6, 7, 8, 12, 21, 23, 24]:
    means = [F[i::q].mean() for i in range(q)]
    print("mod %2d: spread of class means = %.4f (noise %.4f)" % (q, max(means) - min(means), 0.5 / math.sqrt(L / q) * 2))
# spectrum: largest Fourier peak relative to white noise
spec = np.abs(np.fft.rfft(Fc)) ** 2
spec[0] = 0
k = int(np.argmax(spec)); peak = spec[k] / spec.mean()
print("largest spectral peak: index %d (period %.2f), peak/mean = %.2f (white noise max ~ %.1f)" % (k, L / k, peak, math.log(L / 2)))
# drift: block means
blocks = F.reshape(10, L // 10).mean(axis=1)
print("block means of F:", ["%.3f" % b for b in blocks])
# runs: longest run of equal F
d = np.diff(F); idx = np.flatnonzero(d); runs = np.diff(np.concatenate(([0], idx, [L])))
print("longest run of equal F: %d (expected for fair coin ~ %.1f)" % (runs.max(), math.log2(L) + 1))

# ---- G(y) = D_band(y) mod 2 with D_band(y) = sum_{a in (h, A]} floor(y/a); check F = G(p+h) xor G(p)
y = p
G = np.zeros(L, dtype=np.int64)
for a in range(h + 1, A + 1):
    G += y // a
G &= 1
# F(p) = D_band(p+h) - D_band(p) mod 2 : need G at p+h: recompute for shifted
Gs = np.zeros(L, dtype=np.int64)
for a in range(h + 1, A + 1):
    Gs += (y + h) // a
Gs &= 1
print("F == G(p+h) xor G(p) failures:", int(((Gs ^ G) != F).sum()))
print("P(G=1) =", G.mean(), " ACF(G) lags 1,2,5,20:", ["%.4f" % v for v in acf(G.astype(float) - G.mean(), [1, 2, 5, 20])])

json.dump({"P0": P0, "L": L, "h": h, "A": A, "mean_rows": float(N.mean()), "pF": float(F.mean()),
           "acf_lags": lags, "acf": ac, "peak_index": k, "peak_ratio": float(peak),
           "pG": float(G.mean())}, open(sys.argv[1] if len(sys.argv) > 1 else "part2.json", "w"), indent=1)
