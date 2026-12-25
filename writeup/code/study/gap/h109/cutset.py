#!/usr/bin/env python3
"""Cut set of a free line versus its within-1 support (gapH109).
For a line l tangent to y = Y/x at x0 (slope -Y/x0^2) shifted vertically by c in [-0.5, 0.5]:
  support  = #{x in band : |l(x) - Y/x| <= 1}        (Lemma 2 of h105 bounds it by 8 x0^1.5/sqrt(Y) per interval)
  cutset   = #{x : floor(l(x)) = floor(Y/x)}          (columns where the line separates b from b+: Lemma 1's incidences)
  run      = length of the maximal exact-fit interval of l containing x0
usage: cutset.py Y nlines seed
"""
import sys, math, numpy as np
Y = int(float(sys.argv[1])); n = int(sys.argv[2]); rng = np.random.default_rng(int(sys.argv[3]))
A = math.isqrt(Y); z = int(round(Y ** (1 / 3)))
xs = np.arange(z + 1, A + 1, dtype=np.int64); F = (Y // xs).astype(float); f = Y / xs
rows = []
for _ in range(n):
    x0 = math.exp(rng.uniform(math.log(z + 1), math.log(A)))
    c = rng.uniform(-0.5, 0.5)
    s = -Y / x0 ** 2; b = Y / x0 - s * x0 + c
    l = s * xs + b
    supp = np.abs(l - f) <= 1
    cut = np.floor(l) == F
    i0 = int(np.searchsorted(xs, x0))
    # maximal run of cut around i0
    if 0 <= i0 < len(xs) and cut[i0]:
        a = i0
        while a > 0 and cut[a - 1]: a -= 1
        e = i0
        while e + 1 < len(xs) and cut[e + 1]: e += 1
        run = e - a + 1
    else: run = 0
    bound = 8 * x0 ** 1.5 / math.sqrt(Y)
    hs = x0 / (0.692543 * Y ** (1 / 3))
    rows.append((x0, supp.sum(), cut.sum(), run, bound, hs))
rows = np.array(rows)
print(f"Y={Y:.3g}: {n} lines; means of ratios: cutset/support={np.mean(rows[:,2]/np.maximum(rows[:,1],1)):.3f}  support/bound={np.mean(rows[:,1]/rows[:,4]):.3f}  cutset/bound={np.mean(rows[:,2]/rows[:,4]):.3f}  run/hullspacing={np.mean(rows[:,3]/rows[:,5]):.2f}  run/support={np.mean(rows[:,3]/np.maximum(rows[:,1],1)):.3f}")
# by dyadic x0
for k in range(int(math.log2(A / z)) + 1):
    sel = (rows[:, 0] >= z * 2 ** k) & (rows[:, 0] < z * 2 ** (k + 1))
    if sel.sum() == 0: continue
    r = rows[sel]
    print(f"  x0 in [{z*2**k}, {z*2**(k+1)}): n={sel.sum():4d} support mean={r[:,1].mean():7.1f} cutset mean={r[:,2].mean():7.1f} run mean={r[:,3].mean():6.1f} (median {np.median(r[:,3]):.0f}) | bound={r[:,4].mean():7.1f} hullspacing={r[:,5].mean():6.1f}")
