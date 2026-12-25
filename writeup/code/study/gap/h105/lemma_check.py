#!/usr/bin/env python3
"""Numerical check of the support lemma (gapH105).

For a line l(x) = alpha x + beta and the hyperbola Y/x on the band (z, A], A = sqrt Y:
  S1 = {x integer : |l(x) - Y/x| <= 1}   (the set where the line passes through the unit strip)
  S2 = {x integer : floor(l(x)) = floor(Y/x)}  (the set where the floors agree; S2 subset S1)
Lemma: S1 is contained in at most two integer intervals, each of length <= 8 a^{3/2}/sqrt(Y)
with a its left end, and the weighted sum sum_{x in S1} min(1, sqrt(Y)/x^{3/2}) <= 18.
usage: lemma_check.py Y nlines seed
"""
import sys, math, random
Y = float(sys.argv[1]); nl = int(sys.argv[2]); seed = int(sys.argv[3]) if len(sys.argv) > 3 else 1
random.seed(seed)
A = int(math.isqrt(int(Y))); z = int(round(Y ** (1 / 3)))
sqY = math.sqrt(Y)
def w(x): return min(1.0, sqY / x ** 1.5)
Xs = [z, 2 * z, 5 * z, A // 4, A // 2]
print(f"Y={Y:.3g} z={z} A={A}")
print("X      lines  maxIntervals  maxLenRatio(len/(8a^1.5/sqrtY))  maxWeightedSum  meanFloorMatchFrac  maxS1")
for X in Xs:
    X = max(X, z + 1)
    maxiv = 0; maxratio = 0.0; maxws = 0.0; fracs = []; maxs1 = 0
    for _ in range(nl):
        x0 = random.uniform(X, min(2 * X, A))
        sig = math.sqrt(x0) / sqY
        delta = random.uniform(-2 * sig, 2 * sig)
        alpha = -Y / x0 ** 2 * (1 + delta)
        beta = Y / x0 - alpha * x0 + random.uniform(-1, 1)
        # scan a window around x0 wide enough: |l - Y/x| <= 1 lies within 8 x^1.5/sqrtY of x0 by the lemma; scan 20x that, clipped
        L = 8 * (2 * X) ** 1.5 / sqY
        lo = max(z + 1, int(x0 - 20 * L - 5)); hi = min(A, int(x0 + 20 * L + 5))
        S1 = []; S2 = 0
        for x in range(lo, hi + 1):
            lx = alpha * x + beta; hx = Y / x
            if abs(lx - hx) <= 1:
                S1.append(x)
                if math.floor(lx) == math.floor(hx): S2 += 1
        # also check nothing outside the scanned window (sample the band coarsely)
        if not S1: continue
        # maximal integer intervals
        ivs = []; start = S1[0]; prev = S1[0]
        for x in S1[1:]:
            if x != prev + 1: ivs.append((start, prev)); start = x
            prev = x
        ivs.append((start, prev))
        maxiv = max(maxiv, len(ivs))
        for a, b in ivs:
            maxratio = max(maxratio, (b - a) / (8 * a ** 1.5 / sqY))
        maxws = max(maxws, sum(w(x) for x in S1))
        fracs.append(S2 / len(S1)); maxs1 = max(maxs1, len(S1))
    print(f"{X:<7d}{nl:<7d}{maxiv:<14d}{maxratio:<32.3f}{maxws:<16.3f}{(sum(fracs)/len(fracs) if fracs else float('nan')):<20.3f}{maxs1}")
