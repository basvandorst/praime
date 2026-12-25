#!/usr/bin/env python3
"""gapH112: for each exact-fit piece, how many vertices of its local lower hull are vertices of the GLOBAL
lower hull chain (the hull-walk chain), and how many are end effects; which chain carries the binding edge.
usage: analyze.py Y   (needs tc_Y.json from twochain.py)
"""
import sys, math, json
from fractions import Fraction
import numpy as np
Y = int(float(sys.argv[1])); d = json.load(open(f"tc_{Y}.json"))
z, A = d['z'], d['A']; xs = np.arange(z + 1, A + 1, dtype=np.int64); F = Y // xs
def cross(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
def lower_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) <= 0: h.pop()
        h.append(p)
    return h
def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) >= 0: h.pop()
        h.append(p)
    return h
B = [(int(x), int(f)) for x, f in zip(xs, F)]
G = set(lower_hull(B))               # global lower-hull vertices of b (= hull-walk chain shifted by 1)
tot_local = tot_global = tot_end = 0; bind_upper = bind_lower = 0; interior_nonglobal = 0
for (u, v) in d['pieces']:
    pts = B[u - z - 1: v - z]
    L = lower_hull(pts); U = upper_hull(pts)
    gl = sum(1 for p in L if p in G)
    tot_local += len(L); tot_global += gl
    # end effects: local lower vertices that are not global vertices and are not the two endpoints
    inner = [p for p in L[1:-1] if p not in G]
    interior_nonglobal += len(inner)
    tot_end += len(L) - gl
    # binding strip
    if len(pts) > 2:
        best = None
        for chain, other, sgn in ((U, L, 1), (L, U, -1)):
            for (x1, y1), (x2, y2) in zip(chain[:-1], chain[1:]):
                w = max(sgn * (Fraction(y1) + Fraction(y2 - y1, x2 - x1) * (x - x1) - y) for x, y in other)
                if best is None or w < best[0]: best = (w, sgn)
        if best[1] == 1: bind_upper += 1
        else: bind_lower += 1
M = len(d['pieces'])
print(json.dumps(dict(Y=Y, M=M, Vplus=d['Vplus'], global_vertices=len(G) - 1,
    local_lower_vertices_per_piece=tot_local / M, of_which_global=tot_global / M, non_global=tot_end / M,
    interior_non_global_per_piece=interior_nonglobal / M, binding_edge_on_upper_chain=bind_upper, on_lower_chain=bind_lower), indent=1))
