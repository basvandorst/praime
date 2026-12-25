#!/usr/bin/env python3
"""gapH126 referee, item 1 and 6: independent check of the integer edge criterion of h122 against the band hull,
and the q-distribution of the hull's edge directions.
For each primitive (q, p') with tangent point in the band and lambda <= Lam: lines p'x + qy = m, m = floor(G)+1+j;
E_v = 1 iff the first line carrying a lattice point of the band region carries >= 2 (counted directly, without the
quadratic-formula shortcut: enumerate x = m*pbar mod q in the chord by brute force over the chord interval).
usage: ref_edge.py Y Lam
"""
import sys, math
Y = int(float(sys.argv[1])); Lam = float(sys.argv[2]); Y1 = Y + 1
A = math.isqrt(Y); z = int(round(Y ** (1/3)))
# hull
pts = [(x, Y // x + 1) for x in range(z + 1, A + 1)]
h = []
for p in pts:
    while len(h) >= 2 and (h[-1][0]-h[-2][0])*(p[1]-h[-2][1]) - (h[-1][1]-h[-2][1])*(p[0]-h[-2][0]) <= 0: h.pop()
    h.append(p)
edges = {}
for (x1, y1), (x2, y2) in zip(h[:-1], h[1:]):
    g = math.gcd(x2 - x1, y1 - y2); d = ((x2 - x1)//g, (y1 - y2)//g); edges[d] = edges.get(d, 0) + 1
print(f"Y={Y} V={len(h)-1} distinct edge dirs={len(edges)} repeated={sum(1 for c in edges.values() if c>1)}")
nmax = int((Lam * math.sqrt(Y1) / 2) ** (2/3))
Eset = set(); lam_of = {}
q = 1
while q * q <= nmax:
    for pp in range(q, nmax // q + 1):
        if math.gcd(pp, q) != 1: continue
        xv2 = Y1 * q / pp
        if not (z * z < xv2 <= (A + 1) ** 2): continue
        n = q * pp; G2 = 4 * n * Y1; m0 = math.isqrt(G2)
        lam_of[(q, pp)] = 2 * n ** 1.5 / math.sqrt(Y1)
        if m0 * m0 == G2: continue
        pb = 0 if q == 1 else pow(pp, -1, q)
        for j in range(200):
            m = m0 + 1 + j
            disc = m*m - 4*pp*q*Y1
            if disc < 0: continue
            s = math.isqrt(disc)
            lo = (m - s) // (2*pp) - 1; hi = (m + s) // (2*pp) + 1
            cnt = 0
            for x in range(max(lo, 1), hi + 1):
                if pp*x*x - m*x + q*Y1 <= 0 and (x - m*pb) % q == 0: cnt += 1
            if cnt >= 1:
                if cnt >= 2: Eset.add((q, pp))
                break
    q += 1
hull_dirs = set(edges)
a = hull_dirs - Eset; b = Eset - hull_dirs
print(f"directions tested={len(lam_of)} |E=1|={len(Eset)} hull-not-E={len(a)} E-not-hull={len(b)}")
for d in sorted(a): print("  hull not E:", d, "lambda=%.1f" % lam_of.get(d, 2*(d[0]*d[1])**1.5/math.sqrt(Y1)), "in tested set:", d in lam_of)
for d in sorted(b): print("  E not hull:", d, "lambda=%.1f" % lam_of[d])
Q0 = Y ** (1/18)
big = sum(c for d, c in edges.items() if d[0] > Q0)
print(f"edges with q > Y^(1/18)={Q0:.2f}: {big}/{len(h)-1} = {big/(len(h)-1):.3f}; candidate dirs with q>Q0: {sum(1 for d in lam_of if d[0]>Q0)}/{len(lam_of)} = {sum(1 for d in lam_of if d[0]>Q0)/len(lam_of):.3f}")
