"""Independent check: lower hull of the column-minimal points above ab = Y via Andrew's monotone chain
(plain Python ints), compared with the walk's true vertices; shell rows by plain integer floors."""
import sys, json
from math import isqrt
import gmpy2
from hull import Stat
from walk import hull_edges
from hullcmp import true_vertices

def lower_hull(pts):            # pts sorted by x increasing
    H = []
    for q in pts:
        while len(H) >= 2:
            (x0, y0), (x1, y1) = H[-2], H[-1]
            if (x1 - x0) * (q[1] - y0) - (y1 - y0) * (q[0] - x0) <= 0: H.pop()   # not a left turn: drop
            else: break
        H.append(q)
    return H

for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
    for h in [20, 1000]:
        p = int(gmpy2.next_prime(x0)); A = isqrt(p + h); z = int(round(p ** 0.41))
        res = {}
        for Y in (p, p + h):
            pts = [(a, Y // a + 1) for a in range(z + 1, A + 1)]
            bf = lower_hull(pts)
            v, _ = hull_edges(z + 1, A, Y)
            tv = true_vertices(v)[::-1]           # walk goes leftwards
            res[Y - p] = dict(brute=len(bf), walk=len(tv), same=(bf == tv))
        shell_bf = [a for a in range(z + 1, A + 1) if (p + h) // a > p // a]
        shell_cond = [a for a in range(z + 1, A + 1) if (p % a) + h >= a]
        print(json.dumps(dict(x0=x0, h=h, hulls=res, shell_rows=len(shell_bf), shell_identity_ok=(shell_bf == shell_cond))))
