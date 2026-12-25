#!/usr/bin/env python3
"""Exact f-vector of conv(rB cap Z^4) via Qhull, facets merged by exact primitive integer normal.
usage: hull4.py r
"""
import sys, math, itertools
import numpy as np
from math import gcd
from scipy.spatial import ConvexHull

def surface_points(r):
    R = int(math.floor(r)); r2 = r * r; pts = []
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            s = r2 - x*x - y*y
            if s <= 0: continue
            for z in range(-int(math.sqrt(s)) - 1, int(math.sqrt(s)) + 2):
                t = s - z*z
                if t <= 0: continue
                wmax = int(math.floor(math.sqrt(t)))
                if wmax*wmax >= t: wmax -= 1
                if wmax < 0: continue
                pts.append((x, y, z, wmax)); pts.append((x, y, z, -wmax))
    return np.unique(np.array(pts, dtype=np.int64), axis=0)

def normal4(P):  # P: 4 points (int64) -> primitive integer normal of their hyperplane (sign fixed later)
    D = (P[1:] - P[0]).astype(object)  # 3 x 4
    n = []
    for i in range(4):
        M = [[D[a][b] for b in range(4) if b != i] for a in range(3)]
        det = (M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0]) + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]))
        n.append((-1)**i * det)
    g = 0
    for x in n: g = gcd(g, abs(int(x)))
    if g == 0: return None
    n = [int(x)//g for x in n]
    return n

def main():
    r = float(sys.argv[1])
    pts = surface_points(r)
    hull = ConvexHull(pts, qhull_options='Qt')
    V = set(hull.vertices.tolist())
    facets = {}  # normal -> set of vertex indices
    for simp in hull.simplices:
        P = pts[simp]
        n = normal4(P)
        if n is None: continue
        # outward: <n, P0> > 0 since origin inside
        if sum(int(n[i]) * int(P[0][i]) for i in range(4)) < 0: n = [-x for x in n]
        n = tuple(n)
        facets.setdefault(n, set()).update(simp.tolist())
    f3 = len(facets)
    # 2-faces and edges from each facet's 3-d polytope
    f2x2 = 0; edges = set()
    for n, vs in facets.items():
        vs = sorted(vs); P = pts[vs]
        # project to the hyperplane: pick 3 independent directions via SVD on floats
        D = (P - P[0]).astype(float)
        U, S, Vt = np.linalg.svd(D, full_matrices=False)
        B = Vt[:3]
        Q = D @ B.T
        if len(vs) == 4:
            f2x2 += 4
            for a, b in itertools.combinations(vs, 2): edges.add((a, b))
            continue
        h3 = ConvexHull(Q, qhull_options='Qt')
        faces = {}
        for s in h3.simplices:
            pp = P[s]  # 3 points in Z^4: 2-face normal within hyperplane: group by exact affine span
            # exact key: the 2-plane through the 3 points: use normalised Plücker-like key via 4d normal n and a second normal
            # simpler: group by float plane equation rounded
            eq = h3.equations[len(faces) if False else 0]
            faces.setdefault(None, 0)
        # robust grouping: use equations with rounding
        eqs = np.round(h3.equations / np.linalg.norm(h3.equations[:, :3], axis=1)[:, None], 7)
        keys = [tuple(e) for e in eqs]
        groups = {}
        for s, k in zip(h3.simplices, keys):
            groups.setdefault(k, set()).update(s.tolist())
        f2x2 += len(groups)
        for k, g in groups.items():
            g = sorted(g); QQ = Q[g]
            # polygon edges: 2-d hull of the points in the plane
            # project to 2-d
            D2 = QQ - QQ[0]; U2, S2, Vt2 = np.linalg.svd(D2, full_matrices=False)
            Q2 = D2 @ Vt2[:2].T
            if len(g) == 3:
                cyc = list(range(3))
            else:
                h2 = ConvexHull(Q2); cyc = h2.vertices.tolist()
            for i in range(len(cyc)):
                a, b = vs[g[cyc[i]]], vs[g[cyc[(i+1) % len(cyc)]]]
                edges.add((min(a, b), max(a, b)))
    f2 = f2x2 // 2
    f0 = len(V); f1 = len(edges)
    print(f"HULL r={r} npts={len(pts)} f0={f0} f1={f1} f2={f2} f3={f3} euler={f0-f1+f2-f3} f2x2={f2x2}")

if __name__ == '__main__':
    main()
