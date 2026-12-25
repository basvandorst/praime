"""Hypothesis M superseded: per-direction Diophantine dichotomy for alpha_v(k) = (k1 n + k2 N)/sqrt(n).

v = (p', -q) primitive, n = p'^2 + q^2, N = q * p'^{-1} mod n (so N^2 = -1 mod n).
Claim: with A = k1 n + k2 N, j = nearest integer to A/sqrt n, D = A^2 - j^2 n:
  D = -k2^2 (mod n); frozen iff D = -k2^2 exactly; otherwise |D| >= n - k2^2 and
  ||A/sqrt n|| >= (n - k2^2)/(2|A| + 1) >= (1 - k2^2/n)/(2K + 1), K = |k1| + |k2|.
Numerics at R = 1e5, H = 600, cell n in [2000, 2300]:
  (a) check the dichotomy on every v and every mode |k|_inf <= 6;
  (b) small-value counts #{v : ||k.alpha_v|| < 1/H} for four modes vs 2|cell|/H, split frozen/non-frozen;
  (c) 2-d discrepancy (star, on a grid) of (phi_r, theta_r) over r in [R, R+H) and non-frozen v;
  (d) per-direction discrepancy against the ETK bound.
"""
import json, math, sys
from math import gcd, isqrt
import numpy as np

R, H = 100000, 600
NLO, NHI = 2000, 2300
QMAX = 6

def frac(x):
    return x - math.floor(x)

def dist(x):
    f = frac(x)
    return min(f, 1 - f)

dirs = []
for q in range(1, isqrt(NHI) + 1):
    for p in range(1, isqrt(NHI) + 1):
        n = p * p + q * q
        if n < NLO or n > NHI or gcd(p, q) != 1:
            continue
        N = (q * pow(p, -1, n)) % n
        assert (N * N + 1) % n == 0
        dirs.append((p, q, n, N))
print("directions in cell:", len(dirs))

# (a) dichotomy check and frozen census
viol = 0
frozen_any = set()
frozen_mode = {}
lb_min = 10.0
for idx, (p, q, n, N) in enumerate(dirs):
    sq = math.sqrt(n)
    for k1 in range(-QMAX, QMAX + 1):
        for k2 in range(-QMAX, QMAX + 1):
            if k1 == 0 and k2 == 0:
                continue
            A = k1 * n + k2 * N
            j = round(A / sq)
            D = A * A - j * j * n
            assert (D + k2 * k2) % n == 0
            fro = (D == -k2 * k2)
            d = dist(A / sq)
            K = abs(k1) + abs(k2)
            if fro:
                frozen_any.add(idx)
                frozen_mode.setdefault((k1, k2), set()).add(idx)
            else:
                lb = (n - k2 * k2) / (sq * (2 * abs(A) + sq))
                if d < lb * (1 - 1e-9):
                    viol += 1
                lb_min = min(lb_min, d / lb)
print("dichotomy violations:", viol, " min over non-frozen (v,k) of ||k.alpha|| / [(n-k2^2)/(sqrt n (2|A|+sqrt n))] (>= 1 predicted):", round(lb_min, 6))
print("frozen for some |k|<=%d:" % QMAX, len(frozen_any), " of", len(dirs))

# (b) small-value counts
modes = [(1, 0), (0, 1), (1, 1), (1, -1)]
cnt = {}
for k in modes:
    c_f = c_n = 0
    for idx, (p, q, n, N) in enumerate(dirs):
        A = k[0] * n + k[1] * N
        if dist(A / math.sqrt(n)) < 1.0 / H:
            if idx in frozen_mode.get(k, set()):
                c_f += 1
            else:
                c_n += 1
    cnt[str(k)] = dict(frozen=c_f, nonfrozen=c_n, expected_uniform=2 * len(dirs) / H)
    print("mode", k, "small values: frozen", c_f, "non-frozen", c_n, " (uniform expectation %.2f)" % (2 * len(dirs) / H))

# (c) 2-d discrepancy over non-frozen v and r in [R, R+H)
nonf = [d for i, d in enumerate(dirs) if i not in frozen_any]
pts = []
for (p, q, n, N) in nonf:
    t = math.sqrt(n)
    r = np.arange(R, R + H, dtype=np.float64)
    rt = r * t
    phi = rt - np.floor(rt)
    th = (np.floor(rt) * N / n) % 1.0
    # exact: floor(rt) is an integer < 2^53? rt ~ 1e5*48 = 5e6 fine
    pts.append(np.stack([phi, th], 1))
P = np.concatenate(pts)
M = len(P)
G = 50
Hc, _, _ = np.histogram2d(P[:, 0], P[:, 1], bins=G, range=[[0, 1], [0, 1]])
C = np.cumsum(np.cumsum(Hc, 0), 1) / M
ii = (np.arange(1, G + 1) / G)
exp = np.outer(ii, ii)
star = float(np.abs(C - exp).max())
print("non-frozen directions:", len(nonf), " points:", M, " star discrepancy on %dx%d grid: %.5f" % (G, G, star), " (1/sqrt(M) = %.5f)" % (1 / math.sqrt(M)))

# (d) per-direction discrepancy, compare with ETK bound (Q = sqrt H): 1/Q + sum_{|k|<=Q} (1/r(k)) min(1, 1/(H ||k.alpha||))
Q = 3  # ETK with small Q: bound 1/Q + sum (1/r(k)) min(1, 1/(H||k.alpha||)); larger Q only worsens it at H = 600, T = 46
per = []
for (p, q, n, N) in nonf[:200]:
    t = math.sqrt(n)
    r = np.arange(R, R + H, dtype=np.float64)
    rt = r * t
    phi = rt - np.floor(rt)
    th = (np.floor(rt) * N / n) % 1.0
    Hc, _, _ = np.histogram2d(phi, th, bins=20, range=[[0, 1], [0, 1]])
    C = np.cumsum(np.cumsum(Hc, 0), 1) / H
    ii = np.arange(1, 21) / 20
    d_emp = float(np.abs(C - np.outer(ii, ii)).max())
    b = 1.0 / Q
    for k1 in range(-Q, Q + 1):
        for k2 in range(-Q, Q + 1):
            if k1 == 0 and k2 == 0:
                continue
            A = k1 * n + k2 * N
            dd = dist(A / t)
            b += min(1.0, 1.0 / (H * dd)) / (max(1, abs(k1)) * max(1, abs(k2)))
    per.append((d_emp, b))
per = np.array(per)
print("per-direction (200 non-frozen): empirical star discrepancy mean %.4f max %.4f; ETK bound mean %.3f max %.3f" % (per[:, 0].mean(), per[:, 0].max(), per[:, 1].mean(), per[:, 1].max()))

json.dump(dict(R=R, H=H, cell=[NLO, NHI], ndirs=len(dirs), viol=viol, lb_min=lb_min, frozen_any=len(frozen_any),
               counts=cnt, nonfrozen=len(nonf), points=M, star=star, per_mean=float(per[:, 0].mean()), per_max=float(per[:, 0].max()),
               etk_mean=float(per[:, 1].mean())), open(sys.argv[1] if len(sys.argv) > 1 else "/tmp/claude-1000/s/369893850648/scratchpad/gapH92/dioph.json", "w"), indent=1)
