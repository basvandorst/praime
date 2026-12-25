"""Checks of the three deterministic facts used in the proof of Lemma (L), on real disc hulls.
 (a) depth bound: for every edge normal u (primitive) of P_r, d_u := r - h_P(u)/|u| <= |u|^2/(2r) + 1/|u|.
 (b) lost edge directions of P_r (not edge directions of P_{r+D}) all have h_{P_{r+D}}(u) > h_{P_r}(u),
     and the maximiser is a NEW vertex z whose angle to u satisfies alpha <= sqrt(2(D + d_u)/r) (1 + 2 alpha^2).
 (c) gained edges <= 2 * (number of new vertices); every new edge has a new vertex as an endpoint.
"""
import sys, math, random
from math import isqrt, gcd
Q = 1 << 16

def cross(o, a, b): return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
def upper_hull(pts):
    h = []
    for p in pts:
        while len(h) >= 2 and cross(h[-2], h[-1], p) >= 0: h.pop()
        h.append(p)
    return h
def hull(S):
    xmax = isqrt(S) // Q; Q2 = Q*Q
    up = [(x, isqrt(S - Q2*x*x) // Q) for x in range(-xmax, xmax+1)]
    pts = sorted(set(up + [(x, -y) for (x, y) in up]))
    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0: lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0: upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]   # ccw

def edges(verts):
    """return dict primitive outward normal -> (support value, endpoints)"""
    n = len(verts); E = {}
    for i in range(n):
        a = verts[i]; b = verts[(i+1) % n]
        dx, dy = b[0]-a[0], b[1]-a[1]
        g = gcd(abs(dx), abs(dy)); dx //= g; dy //= g
        nrm = (dy, -dx)   # outward for ccw polygon
        E[nrm] = (nrm[0]*a[0] + nrm[1]*a[1], a, b)
    return E

def S_of(r): return int(round(r*r*Q*Q))

def main():
    R = int(sys.argv[1]); nr = int(sys.argv[2]); random.seed(3)
    D = 0.25 * R ** (-1/3)
    worst_a = 0.0; viol_a = 0; viol_b = 0; viol_c = 0; nlost = 0; ngain = 0; worst_alpha_ratio = 0.0
    for _ in range(nr):
        r = R * (1 + random.random())
        V0 = hull(S_of(r)); V1 = hull(S_of(r + D))
        # orientation check
        assert sum(cross(V0[0], V0[i], V0[i+1]) for i in range(1, len(V0)-1)) > 0
        E0 = edges(V0); E1 = edges(V1)
        set0, set1 = set(V0), set(V1)
        newV = set1 - set0
        # (a)
        for u, (h, a, b) in E0.items():
            t = math.hypot(*u); d = r - h / t
            bound = t*t/(2*r) + 1/t
            worst_a = max(worst_a, d / bound)
            if d > bound + 1e-9: viol_a += 1
        # (b)
        for u, (h, a, b) in E0.items():
            if u in E1: continue
            nlost += 1
            t = math.hypot(*u); d = r - h / t
            h1 = max(u[0]*z[0] + u[1]*z[1] for z in V1)
            if not h1 > h: viol_b += 1; continue
            zs = [z for z in V1 if u[0]*z[0] + u[1]*z[1] == h1]
            if not any(z in newV for z in zs): viol_b += 1; continue
            z = [z for z in zs if z in newV][0]
            ang = abs(math.atan2(u[1], u[0]) - math.atan2(z[1], z[0]))
            ang = min(ang, 2*math.pi - ang)
            bnd = math.sqrt(2*(D + d)/r) * (1 + 2*ang*ang)
            worst_alpha_ratio = max(worst_alpha_ratio, ang / bnd)
            if ang > bnd: viol_b += 1
        # (c)
        gained = [u for u in E1 if u not in E0]; ngain += len(gained)
        if len(gained) > 2*len(newV): viol_c += 1
        for u in gained:
            h, a, b = E1[u]
            if a not in newV and b not in newV: viol_c += 1
    print(dict(R=R, nr=nr, D=D, lost_total=nlost, gained_total=ngain, depth_ratio_max=round(worst_a, 4),
               viol_depth=viol_a, viol_lost=viol_b, alpha_ratio_max=round(worst_alpha_ratio, 4), viol_gain=viol_c))

main()
