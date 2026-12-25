#!/usr/bin/env python3
"""gapH41: numerical checks of the lemmas of PROOF.md on the disc x^2 + y^2 <= S (S integer, r = sqrt S).

Lemma 1 (edge criterion, exact): hull edge normals == primitive v whose supporting lattice line holds >= 2 points.
Lemma 2 (lattice-line geometry, exact on the disc): points on line m0 - j sit at along-line phases theta_j + Z with
         theta_j = theta_0 - j s_v (mod 1), s_v = N_v / t^2, N_v^2 == -1 (mod t^2); count = #{k : |theta_j + k| < W_j/2},
         W_j^2 = 8 (j + phi)/lambda - (j + phi)^2 / t^4.
Lemma 4' (Diophantine): ||h N_v / t^2|| >= 1/(sqrt 2 t) for 1 <= h <= t/sqrt 2.
Lemma 7 (perimeter): sum over edges of t_e <= perimeter.
"""
import sys, math, random
import numpy as np
from math import gcd, isqrt

S = int(sys.argv[1]) if len(sys.argv) > 1 else 4000037      # r = 2000.009...
r = math.sqrt(S)

# ---------- exact hull of the lattice points in the disc ----------
def hull_vertices(S):
    R = isqrt(S)
    xs = np.arange(-R, R + 1, dtype=np.int64)
    ymax = np.array([isqrt(S - int(x) * int(x)) for x in xs], dtype=np.int64)
    pts_up = list(zip(xs.tolist(), ymax.tolist()))
    pts_lo = list(zip(xs.tolist(), (-ymax).tolist()))
    def chain(points):           # monotone chain, points sorted by x; returns upper hull
        h = []
        for p in points:
            while len(h) >= 2 and (h[-1][0] - h[-2][0]) * (p[1] - h[-2][1]) - (h[-1][1] - h[-2][1]) * (p[0] - h[-2][0]) >= 0:
                h.pop()
            h.append(p)
        return h
    up = chain(pts_up)
    lo = chain([(-x, -y) for (x, y) in pts_lo[::-1]])   # rotate by pi, then rotate back
    lo = [(-x, -y) for (x, y) in lo]
    verts = up[:-1] + lo[:-1] if up[-1] == lo[0] or True else up + lo
    # remove duplicates at the junctions
    out = []
    for p in up + lo:
        if not out or out[-1] != p:
            out.append(p)
    if out[0] == out[-1]:
        out.pop()
    return out

V = hull_vertices(S)
nV = len(V)
edges = []
for i in range(nV):
    A, B = V[i], V[(i + 1) % nV]
    dx, dy = B[0] - A[0], B[1] - A[1]
    g = gcd(abs(dx), abs(dy)); w = (dx // g, dy // g)
    v = (w[1], -w[0])            # outward normal candidate (orientation fixed below)
    # outward: <A, v> should be the max; check sign using the centre (origin inside)
    if A[0] * v[0] + A[1] * v[1] < 0:
        v = (-v[0], -v[1])
    edges.append((v, g + 1, abs(dx) + abs(dy)))      # normal, number of lattice points on the edge, length proxy
edge_normals = {e[0] for e in edges}
print(f"S = {S}, r = {r:.4f}: hull vertices = {nV}, edges = {len(edges)}, f0/r^(2/3) = {nV / r**(2/3):.4f}")
assert len(edge_normals) == len(edges), "normals not distinct"

# ---------- Lemma 1 / 2: direction-by-direction criterion ----------
def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x, y = egcd(b, a % b)
    return (g, y, x - (a // b) * y)

def analyse(v, jmax=None):
    """v = (p', -q) outward normal, primitive. Returns dict with phases, counts, N_v, criterion."""
    pp, mq = v
    q = -mq
    t2 = pp * pp + q * q
    t = math.sqrt(t2)
    w = (q, pp)                                  # direction along the line, |w| = t
    # e with <e, v> = 1 : pp*e0 - q*e1 = 1
    g, x, y = egcd(pp, -q)                       # pp*x + (-q)*y = g = +-1
    if g == -1: x, y = -x, -y
    e = (x, y)
    assert pp * e[0] - q * e[1] == 1
    Nv = e[0] * w[0] + e[1] * w[1]               # <e, w>
    assert (Nv * Nv + 1) % t2 == 0, "N^2 != -1 mod t^2"
    G = r * t                                    # support value <x_v, v> for the disc, x_v = r v/t
    m0 = math.floor(G); phi = G - m0
    lam = t ** 3 / r
    out = {"t": t, "t2": t2, "N": Nv % t2, "s": (Nv % t2) / t2, "lam": lam, "phi": phi, "lines": []}
    if jmax is None:
        jmax = int(lam / 8) + 4
    first = None
    for j in range(jmax + 1):
        m = m0 - j
        # lattice points on the line: m e + k w, inside the disc
        # solve for k range: |m e + k w|^2 <= S  (quadratic in k)
        A = t2; B = 2 * (m * (e[0] * w[0] + e[1] * w[1])); C = m * m * (e[0] ** 2 + e[1] ** 2) - S
        disc = B * B - 4 * A * C
        if disc < 0:
            cnt = 0; ks = []
        else:
            sq = math.sqrt(disc)
            klo = math.ceil((-B - sq) / (2 * A) - 1e-12); khi = math.floor((-B + sq) / (2 * A) + 1e-12)
            ks = [k for k in range(klo, khi + 1) if (m * e[0] + k * w[0]) ** 2 + (m * e[1] + k * w[1]) ** 2 <= S]
            cnt = len(ks)
            on_circle = any((m * e[0] + k * w[0]) ** 2 + (m * e[1] + k * w[1]) ** 2 == S for k in ks)
        # along-line coordinate relative to the foot of x_v (same as relative to x_v), in units t
        thetas = [((m * e[0] + k * w[0]) * w[0] + (m * e[1] + k * w[1]) * w[1]) / t2 - (r / t) * 0.0 for k in ks]
        # x_v = r v / t has <x_v, w> = 0, so the along coordinate of the foot is 0: phases are these mod 1
        theta_j = ((m * (e[0] * w[0] + e[1] * w[1])) / t2) % 1.0      # phase of the point k = 0
        depth = (j + phi)
        W2 = 8 * depth / lam - 4 * depth ** 2 / t2 ** 2
        W = math.sqrt(W2) if W2 > 0 else 0.0
        # model count: #{k : |theta_j + k| < W/2}
        mc = (math.floor(W / 2 - theta_j - 1e-12) - math.ceil(-W / 2 - theta_j + 1e-12) + 1) if W > 0 else 0
        out["lines"].append((j, cnt, mc, theta_j, W, on_circle if cnt else False))
        if first is None and cnt >= 1:
            first = (j, cnt)
    out["first"] = first
    out["edge_criterion"] = (first is not None and first[1] >= 2)
    return out

random.seed(1)
# (a) every hull edge satisfies the criterion; (b) every primitive v with t <= Tmax satisfying the criterion is a hull edge
fails_a = 0
for (v, npts, _) in edges:
    o = analyse(v)
    if not o["edge_criterion"]:
        fails_a += 1
Tmax = 60
cands = 0; fails_b = 0; count_mismatch = 0; unexplained = 0; phase_fail = 0; dioph_fail = 0; tested = 0
for pp in range(-Tmax, Tmax + 1):
    for mq in range(-Tmax, Tmax + 1):
        if pp == 0 and mq == 0: continue
        if pp * pp + mq * mq > Tmax * Tmax: continue
        if gcd(abs(pp), abs(mq)) != 1: continue
        v = (pp, mq)
        o = analyse(v)
        cands += 1
        if o["edge_criterion"] and v not in edge_normals:
            fails_b += 1
        # Lemma 2 checks: exact count == model count on every examined line; phase recursion theta_j = theta_0 - j s
        for (j, cnt, mc, th, W, oc) in o["lines"]:
            if cnt != mc:
                count_mismatch += 1
                if not oc: unexplained += 1
        th0 = o["lines"][0][3]
        for (j, cnt, mc, th, W, oc) in o["lines"][1:]:
            pred = (th0 - j * o["s"]) % 1.0
            if min(abs(pred - th), 1 - abs(pred - th)) > 1e-9:
                phase_fail += 1
        # Diophantine lemma
        t = o["t"]; t2 = o["t2"]; N = o["N"]
        for h in range(1, int(t / math.sqrt(2)) + 1):
            x = (h * N) % t2
            d = min(x, t2 - x) / t2
            tested += 1
            if d < 1 / (math.sqrt(2) * t) - 1e-12:
                dioph_fail += 1
print(f"Lemma 1: hull edges failing the criterion: {fails_a} of {len(edges)}; criterion-positive directions (t <= {Tmax}) not hull edges: {fails_b} of {cands} directions")
r2 = sum(1 for x in range(-isqrt(S), isqrt(S) + 1) if isqrt(S - x * x) ** 2 == S - x * x)
print(f"Lemma 2: exact-vs-model line counts mismatched: {count_mismatch} (model uses the OPEN disc; lattice points ON the circle: r2(S) = {r2}; mismatched lines without an on-circle point: {unexplained}); phase recursion failures: {phase_fail}")
print(f"Lemma 4' (Diophantine): violations {dioph_fail} of {tested} (h, v) pairs")
# edges with t > Tmax
big = [e for e in edges if e[0][0] ** 2 + e[0][1] ** 2 > Tmax * Tmax]
print(f"hull edges with t > {Tmax}: {len(big)} (not covered by the direction scan)")
# Lemma 7
per = 2 * math.pi * r
sum_t = sum(math.sqrt(e[0][0] ** 2 + e[0][1] ** 2) * (e[1] - 1) for e in edges)
print(f"Lemma 7: sum over edges of length (= t_e * (points-1)) = {sum_t:.1f} <= perimeter {per:.1f}: {sum_t <= per}")
for T in (20, 40, 60, 80):
    n = sum(1 for e in edges if e[0][0] ** 2 + e[0][1] ** 2 >= T * T)
    print(f"   edges with t >= {T}: {n}  (bound perimeter/T = {per / T:.0f})")
# lambda distribution of edges
lams = sorted((e[0][0] ** 2 + e[0][1] ** 2) ** 1.5 / r for e in edges)
print(f"   edge lambda quantiles: 10% {lams[len(lams)//10]:.2f}, 50% {lams[len(lams)//2]:.2f}, 90% {lams[9*len(lams)//10]:.2f}, max {lams[-1]:.1f}")
