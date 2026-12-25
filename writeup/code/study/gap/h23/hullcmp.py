"""Compare the lower integer hulls above ab = p and ab = p + h over the band (z, A], A = isqrt(p+h), z = p^0.41.
Reports true-vertex counts, identical/differing edges, and the differing edges' relation to shell rows."""
import sys, json, math
from math import isqrt
import numpy as np, gmpy2
from hull import Stat
from walk import hull_edges

def true_vertices(verts):
    out = [verts[0]]
    for i in range(1, len(verts) - 1):
        (x0, y0), (x1, y1), (x2, y2) = verts[i - 1], verts[i], verts[i + 1]
        if (x1 - x0) * (y2 - y1) != (y1 - y0) * (x2 - x1):
            out.append(verts[i])
    out.append(verts[-1])
    return out

def edges(tv):
    return set((tv[i], tv[i + 1]) for i in range(len(tv) - 1))

def run(x0, h):
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + h); z = int(round(p ** 0.41))
    a = np.arange(z + 1, A + 1, dtype=np.int64)
    shell = a[(p + h) // a > p // a]
    Stat.ops = 0
    v1, _ = hull_edges(z + 1, A, p); ops1 = Stat.ops; Stat.ops = 0
    v2, _ = hull_edges(z + 1, A, p + h); ops2 = Stat.ops
    t1, t2 = true_vertices(v1), true_vertices(v2)
    e1, e2 = edges(t1), edges(t2)
    common = e1 & e2
    d1, d2 = e1 - e2, e2 - e1
    # shell rows that are vertices of hull(p)
    s1 = set(int(s) for s in shell)
    vert_rows1 = set(x for x, y in t1)
    shell_on_hull = len(s1 & vert_rows1)
    # distance of each differing edge (of hull(p)) to nearest shell row, in columns
    sh = np.sort(shell)
    def dist(e):
        (xa, ya), (xb, yb) = e
        lo, hi = min(xa, xb), max(xa, xb)
        i = np.searchsorted(sh, lo)
        if i < len(sh) and sh[i] <= hi: return 0
        c = []
        if i < len(sh): c.append(int(sh[i] - hi))
        if i > 0: c.append(int(lo - sh[i - 1]))
        return min(c) if c else -1
    dists = sorted(dist(e) for e in d1 | d2)
    # cluster differing edges into connected a-intervals and count clusters
    ivs = sorted((min(e[0][0], e[1][0]), max(e[0][0], e[1][0])) for e in d1 | d2)
    clusters = 0; cur = -1
    for lo, hi in ivs:
        if lo > cur: clusters += 1
        cur = max(cur, hi)
    far = sum(1 for d in dists if d > 0)
    return dict(x0=x0, p=p, h=h, z=z, A=A, band=A - z, shell_rows=len(shell), shell_on_hull_p=shell_on_hull,
                verts_p=len(t1), verts_ph=len(t2), steps_p=len(v1) - 1, steps_ph=len(v2) - 1,
                edges_common=len(common), edges_only_p=len(d1), edges_only_ph=len(d2),
                identical_fraction=round(len(common) / len(e1), 5),
                diff_edges_per_shell_row=round((len(d1) + len(d2)) / max(1, len(shell)), 3),
                diff_edges_per_shell_vertex=round((len(d1) + len(d2)) / max(1, shell_on_hull), 3),
                clusters=clusters, diff_edges_not_touching_a_shell_row=far,
                max_dist_to_shell_row=(dists[-1] if dists else 0), ops_p=ops1, ops_ph=ops2)

if __name__ == "__main__":
    xs = [int(float(s)) for s in sys.argv[1].split(",")]
    hs = [int(s) for s in sys.argv[2].split(",")]
    for x0 in xs:
        for h in hs:
            print(json.dumps(run(x0, h))); sys.stdout.flush()
