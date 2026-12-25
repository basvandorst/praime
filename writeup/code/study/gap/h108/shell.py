#!/usr/bin/env python3
"""Theorem W numerics: the shell {Y < xy <= Y+h, z < x <= A} in the piecewise-linear model.
Upper bound: one point-piece per shell lattice point (E_up = #S).
Lower bound: (1/25) * sum over shell columns x > h of w(x), w = min(1, sqrt(Y) x^-1.5)
  (Lemma 1' + Lemma 2' with slack 2 instead of 1: per-edge weight <= 2*(8*sqrt2+1) < 25).
Also: the hull-difference cost 2 V+ for comparison, and the average of #S over many Y.
usage: shell.py Y h [z]   (z default Y^(1/3))
"""
import sys, math, json
from sympy import divisors

def shell(Y, h, z, A):
    pts = []
    for n in range(Y + 1, Y + h + 1):
        for x in divisors(n):
            if z < x <= A:
                pts.append((x, n // x))
    return pts

def hull_edges(Y, z, A):
    # lower convex hull of b+(x) = (x, floor(Y/x)+1), x in (z, A]; count edges (h105 convention)
    # exact O(A - z) construction via monotone chain (fine up to 1e5 points)
    pts = [(x, Y // x + 1) for x in range(z + 1, A + 1)]
    hull = []
    for p in pts:
        while len(hull) >= 2:
            (x1, y1), (x2, y2) = hull[-2], hull[-1]
            if (x2 - x1) * (p[1] - y1) - (y2 - y1) * (p[0] - x1) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return len(hull) - 1

def main():
    Y = int(float(sys.argv[1])); h = int(sys.argv[2])
    z = int(sys.argv[3]) if len(sys.argv) > 3 else int(round(Y ** (1 / 3)))
    A = math.isqrt(Y + h)
    S = shell(Y, h, z, A)
    cols = sorted(set(x for x, y in S))
    # check: every shell point with x > h has non-shell vertical neighbours
    Sset = set(S); bad = 0
    for (x, y) in S:
        if x > h and (((x, y + 1) in Sset) or ((x, y - 1) in Sset)):
            bad += 1
    w = lambda x: min(1.0, math.sqrt(Y) / x ** 1.5)
    lower = sum(w(x) for x in cols if x > h) / 25
    small = sum(1 for x in cols if h < x <= Y ** (1 / 3) + 1e-9)
    out = dict(Y=Y, h=h, z=z, A=A, shell_points=len(S), shell_columns=len(cols),
               multi_point_columns=len(S) - len(cols), neighbours_in_shell=bad,
               lower_bound=lower, small_columns=small,
               h_ln_A_over_z=h * math.log(A / z), Y13_over_9=Y ** (1 / 3) / 9)
    if A - z <= 2_000_000:
        out['hull_edges_Vplus'] = hull_edges(Y, z, A)
        out['two_hulls'] = 2 * out['hull_edges_Vplus']
    # average of #S over 40 windows near Y
    tot = 0; cnt = 0
    for k in range(40):
        Yk = Y + 1000 * (k + 1)
        tot += len(shell(Yk, h, z, math.isqrt(Yk + h))); cnt += 1
    out['mean_shell_points_40_windows'] = tot / cnt
    print(json.dumps(out, indent=1))
    json.dump(out, open(f'shell_{Y}_{h}.json', 'w'))

if __name__ == '__main__':
    main()
