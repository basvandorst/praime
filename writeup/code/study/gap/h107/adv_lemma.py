#!/usr/bin/env python3
"""Adversarial test of Lemma 2 of gapH105 (referee gapH107).

For each line l(x) = alpha x + beta, S1 = {x in (z, A] integer : |l(x) - Y/x| <= 1}.
Lemma 2 claims: S1 lies in <= 2 integer intervals [a, b] with b - a <= 8 a^1.5 / sqrt(Y);
the theorem uses: weighted sum over S1 of min(1, sqrt(Y) x^-1.5) <= 18.
Line families: (T) exact tangents at x0; (C) chords through two staircase points b(x1), b(x2);
(I) integer slopes -k through a staircase point; (V) near-vertical lines through a staircase point;
(H) horizontal lines y = h; (R) random lines with the fork's recipe.
The whole band is scanned exactly (no window), using exact rational arithmetic for (C), (I), (H).
usage: adv_lemma.py Y
"""
import sys, math, random
from fractions import Fraction as Fr
Y = int(float(sys.argv[1])); A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
sqY = math.sqrt(Y)
def w(x): return min(1.0, sqY / x ** 1.5)
random.seed(3)

def S1_float(alpha, beta):
    # scan whole band with numpy for speed
    import numpy as np
    xs = np.arange(z + 1, A + 1, dtype=np.float64)
    m = np.abs(alpha * xs + beta - Y / xs) <= 1.0
    return [int(v) for v in xs[m]]

def S1_exact(alpha, beta):
    # alpha, beta Fractions; condition |alpha x + beta - Y/x| <= 1  <=>  |alpha x^2 + beta x - Y| <= x
    out = []
    # restrict scan: the lemma predicts support within a few lengths of the tangency; scan all anyway for Y <= 1e8
    for x in range(z + 1, A + 1):
        v = alpha * x * x + beta * x - Y
        if -x <= v <= x: out.append(x)
    return out

def intervals(S):
    if not S: return []
    ivs = []; s = p = S[0]
    for x in S[1:]:
        if x != p + 1: ivs.append((s, p)); s = x
        p = x
    ivs.append((s, p)); return ivs

def report(name, lines, exact=False):
    maxiv = 0; maxratio = 0.0; maxws = 0.0; maxcount_ratio = 0.0; n = 0
    for alpha, beta in lines:
        S = S1_exact(alpha, beta) if exact else S1_float(alpha, beta)
        if not S: continue
        n += 1
        ivs = intervals(S); maxiv = max(maxiv, len(ivs))
        for a, b in ivs:
            L = 8 * a ** 1.5 / sqY
            maxratio = max(maxratio, (b - a) / L)
            maxcount_ratio = max(maxcount_ratio, (b - a + 1) / (L + 1))
        maxws = max(maxws, sum(w(x) for x in S))
    print(f"{name:<34s} lines={n:<5d} maxIntervals={maxiv}  max (b-a)/(8a^1.5/sqrtY)={maxratio:.3f}  max count/(L+1)={maxcount_ratio:.3f}  maxWeight={maxws:.3f} (bound 18)")

# (T) exact tangents at x0 in the band, intercept shifted so the line passes through the strip
T = []
for _ in range(400):
    x0 = math.exp(random.uniform(math.log(z + 1), math.log(A)))
    alpha = -Y / x0 ** 2; beta = Y / x0 - alpha * x0 + random.uniform(-1, 1)
    T.append((alpha, beta))
report("(T) tangents, shifted", T)
# (C) chords through two staircase points, x2 - x1 ranging over scales, exact
C = []
for _ in range(300):
    x1 = random.randint(z + 1, A - 2)
    gap = max(1, int(random.choice([1, 2, 5, 10, 30, 100, 300, 1000]) * random.uniform(0.5, 1.5)))
    x2 = min(A, x1 + gap)
    if x2 == x1: continue
    y1 = Y // x1; y2 = Y // x2
    alpha = Fr(y2 - y1, x2 - x1); beta = y1 - alpha * x1
    C.append((alpha, beta))
report("(C) chords of staircase points", C, exact=True)
# (I) integer slopes -k through a staircase point (k near Y/x0^2)
I = []
for _ in range(300):
    x0 = random.randint(z + 1, A)
    k = max(1, round(Y / x0 ** 2) + random.choice([-1, 0, 0, 1]))
    alpha = Fr(-k); beta = Fr(Y // x0 + k * x0)
    I.append((alpha, beta))
report("(I) integer slopes -k", I, exact=True)
# (V) near-vertical lines through a staircase point
V = []
for _ in range(200):
    x0 = random.randint(z + 1, A)
    alpha = -random.uniform(10, 1e6); beta = (Y // x0) - alpha * x0 + random.uniform(0, 1)
    V.append((alpha, beta))
report("(V) steep lines", V)
# (H) horizontal lines y = h, h near Y/x0
H = []
for _ in range(300):
    x0 = random.randint(z + 1, A); h = Y // x0 + random.choice([0, 1])
    H.append((Fr(0), Fr(h)))
report("(H) horizontal lines", H, exact=True)
# (R) random lines, fork recipe, whole band scanned
R = []
for _ in range(400):
    x0 = math.exp(random.uniform(math.log(z + 1), math.log(A)))
    sig = math.sqrt(x0) / sqY; delta = random.uniform(-2 * sig, 2 * sig)
    alpha = -Y / x0 ** 2 * (1 + delta); beta = Y / x0 - alpha * x0 + random.uniform(-1, 1)
    R.append((alpha, beta))
report("(R) fork recipe, whole band", R)
# sharp tangency length: 2 sqrt2 a^1.5/sqrtY predicted; measure for exact tangents with beta shift 0
best = 0.0
for _ in range(200):
    x0 = math.exp(random.uniform(math.log(2 * z), math.log(A / 2)))
    alpha = -Y / x0 ** 2; beta = Y / x0 - alpha * x0 - 1.0  # line 1 below the curve at tangency: |phi|<=1 widest
    S = S1_float(alpha, beta)
    for a, b in intervals(S):
        best = max(best, (b - a) / (a ** 1.5 / sqY))
print(f"widest measured interval / (a^1.5/sqrtY) = {best:.3f}  (sharp tangency predicts 2*sqrt(2)*... = {2*math.sqrt(2)*1.0:.3f} for phi = -1 at the midpoint: (b-a)^2 <= 16/c with c = 2Y/b^3 gives {4*math.sqrt(2):.3f} at a=b scale; constant 8 in the lemma)")
