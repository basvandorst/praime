#!/usr/bin/env python3
"""h197: hull walk restricted to the top third of the band, x in (B, A], B = floor(Y^(4/9)), using h125's exact
accelerated step (next_vertex). Also the mirrored range (A, Y/B] and brute-force checks."""
import sys, math, json, time, random
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h125')
from accel_walk import next_vertex, Counter

def walk_range(Y, xs, xe):
    """lower hull of {(x, Y//x+1): xs < x <= xe}, starting at the leftmost column xs+1. returns vertex list, counter."""
    x0 = xs + 1; y0 = Y // x0 + 1
    cnt = Counter(); verts = [(x0, y0)]
    while x0 < xe:
        x1, y1, q, p, k = next_vertex(Y, xe, x0, y0, cnt, False, None)
        verts.append((x1, y1)); x0, y0 = x1, y1
    return verts, cnt

def reference(Y, xs, xe):
    h = []
    for x in range(xs + 1, xe + 1):
        p = (x, Y // x + 1)
        while len(h) >= 2:
            (x1, y1), (x2, y2) = h[-2], h[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0: h.pop()
            else: break
        h.append(p)
    return h

C = 0.6925430942
def B_of(Y):
    B = int(round(Y ** (4 / 9)))
    while (B + 1) ** 9 <= Y ** 4: B += 1
    while B ** 9 > Y ** 4: B -= 1
    return B

out = {}
random.seed(197)
# P1
rows = []
for _ in range(30):
    Y = random.randint(10 ** 8, 10 ** 9)
    A = math.isqrt(Y); B = B_of(Y)
    verts, cnt = walk_range(Y, B, A)
    V = len(verts) - 1
    mu = C * Y ** (1 / 3) * math.log(A / B)
    rows.append((Y, B, A, V, mu, V / mu))
ratios = [r[5] for r in rows]
out['P1'] = {'rows': rows, 'mean_ratio': sum(ratios) / len(ratios), 'min': min(ratios), 'max': max(ratios)}
print('P1 mean ratio %.4f min %.3f max %.3f' % (out['P1']['mean_ratio'], min(ratios), max(ratios)))
# P3, P4
p3 = []; p4 = []
for _ in range(5):
    Y = random.randint(10 ** 8, 2 * 10 ** 8)
    A = math.isqrt(Y); B = B_of(Y)
    v1, _ = walk_range(Y, B, A)
    v2, _ = walk_range(Y, A, Y // B)
    ref = reference(Y, B, A)
    p3.append((Y, len(v1) - 1, len(v2) - 1))
    p4.append((Y, ref == v1, len(ref) - 1, len(v1) - 1))
out['P3'] = p3; out['P4'] = p4
print('P3', p3); print('P4', p4)
# slope / denominator statistics of edges on top third vs the bottom block at one Y
Y = rows[0][0]; A = math.isqrt(Y); B = B_of(Y)
vt, _ = walk_range(Y, B, A)
qs = [vt[i + 1][0] - vt[i][0] for i in range(len(vt) - 1)]
ps = [vt[i][1] - vt[i + 1][1] for i in range(len(vt) - 1)]
from math import gcd
dirs = set()
for q, p in zip(qs, ps):
    g = gcd(q, p); dirs.add((q // g, p // g))
out['dirs'] = {'Y': Y, 'edges': len(qs), 'distinct_directions': len(dirs), 'max_q': max(d[0] for d in dirs), 'slopes_ge_1': sum(1 for d in dirs if d[1] >= d[0])}
print('dirs', out['dirs'])
# P2
Y = 10 ** 12; A = math.isqrt(Y); B = B_of(Y)
t = time.time(); verts, cnt = walk_range(Y, B, A); dt = time.time() - t
V = len(verts) - 1; mu = C * Y ** (1 / 3) * math.log(A / B)
out['P2'] = {'Y': Y, 'B': B, 'A': A, 'V_top': V, 'mu_top': mu, 'ratio': V / mu, 'time_s': dt, 'weighted_ops': cnt.weighted(), 'ops_per_vertex': cnt.weighted() / V, 'feas': cnt.feas, 'med': cnt.med, 'quad': cnt.quad}
print('P2', out['P2'])
json.dump(out, open('tophull.json', 'w'), indent=1, default=str)
