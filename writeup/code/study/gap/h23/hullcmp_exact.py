"""Same comparison on the EXACT lower hull (monotone chain over the column-minimal points above ab = Y)."""
import sys, json
from math import isqrt
import numpy as np, gmpy2
from check import lower_hull

def run(x0, h):
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + h); z = int(round(p ** 0.41))
    a = np.arange(z + 1, A + 1, dtype=np.int64)
    shell = a[(p + h) // a > p // a]
    hulls = {}
    for Y in (p, p + h):
        ys = (Y // a + 1).tolist()
        hulls[Y] = lower_hull(list(zip(a.tolist(), ys)))
    t1, t2 = hulls[p], hulls[p + h]
    e1 = set(zip(t1, t1[1:])); e2 = set(zip(t2, t2[1:]))
    common = e1 & e2; d = (e1 - e2) | (e2 - e1)
    s1 = set(shell.tolist()); vr = set(x for x, y in t1)
    sh = np.sort(shell)
    def dist(e):
        lo, hi = e[0][0], e[1][0]
        i = np.searchsorted(sh, lo)
        if i < len(sh) and sh[i] <= hi: return 0
        c = []
        if i < len(sh): c.append(int(sh[i] - hi))
        if i > 0: c.append(int(lo - sh[i - 1]))
        return min(c)
    dists = sorted(dist(e) for e in d)
    ivs = sorted((e[0][0], e[1][0]) for e in d); clusters = 0; cur = -1
    for lo, hi in ivs:
        if lo > cur: clusters += 1
        cur = max(cur, hi)
    # residuals Y - a*b of the vertices of hull(p): Balog-Barany strip check
    resid = [x * y - p for x, y in t1]
    return dict(x0=x0, h=h, shell_rows=len(shell), shell_on_hull_p=len(s1 & vr), verts_p=len(t1), verts_ph=len(t2),
                edges_common=len(common), edges_diff=len(d), identical_fraction=round(len(common) / len(e1), 5),
                diff_edges_per_shell_row=round(len(d) / max(1, len(shell)), 3), clusters=clusters,
                diff_not_touching_shell=sum(1 for q in dists if q > 0), max_dist=(dists[-1] if dists else 0),
                vertex_residual_max=max(resid), two_p13=round(2 * p ** (1 / 3)))

if __name__ == "__main__":
    for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
        for h in [int(s) for s in sys.argv[2].split(",")]:
            print(json.dumps(run(x0, h))); sys.stdout.flush()
