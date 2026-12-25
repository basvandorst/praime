"""Part 1: Filaseta-Trifonov blocks against the hull.  For prime p, window (p, p+h], band (z, A]:
shell rows a with 1 <= (-p) mod a <= h (brute force), hull edges of Y = p + h over the band,
(i) edges vs shell rows: how many edges carry a shell row, gaps in edges between shell-carrying edges,
(ii) FT collinearity: every triple of shell rows a1<a2<a3 with span D satisfying the sufficient condition
     D^3 p/(4 a1^3) + 2 h D/a1 < 1 must be collinear in (a, g = ceil(p/a)) -- proved; here checked,
(iii) FT block count  sum over the band of (p/a^3)^(1/3) da against the number of hull edges."""
import sys, json, math
from math import isqrt
from hull import Stat
from walk import hull_edges
import gmpy2

def run(x0, h):
    p = int(gmpy2.next_prime(x0))
    A = isqrt(p + h); z = int(round(p ** 0.41))
    shell = [a for a in range(z + 1, A + 1) if 1 <= (-p) % a <= h]
    Stat.ops = 0
    verts, xend = hull_edges(z + 1, A, p + h)
    nedges = len(verts) - 1
    # which edge carries each shell row: edges are between consecutive verts (leftwards)
    # vertex columns descending
    cols = [v[0] for v in verts]           # descending
    import bisect
    carrying = set()
    for a in shell:
        # find edge index i with cols[i] >= a > cols[i+1]  (a == cols[i] -> vertex: assign to edge i)
        i = bisect.bisect_left([-c for c in cols], -a)   # first index with cols[i] <= a
        carrying.add(i)
    gaps = []
    idx = sorted(carrying)
    for i in range(1, len(idx)):
        gaps.append(idx[i] - idx[i - 1] - 1)
    # FT collinearity among consecutive triples of shell rows
    g = lambda a: -((-p) // a)             # ceil(p/a)
    viol = 0; forced = 0; collinear = 0; triples = 0
    for i in range(len(shell) - 2):
        a1, a2, a3 = shell[i], shell[i + 1], shell[i + 2]
        D = a3 - a1
        triples += 1
        col = (g(a2) - g(a1)) * (a3 - a2) == (g(a3) - g(a2)) * (a2 - a1)
        collinear += col
        cond = D ** 3 * p / (4 * a1 ** 3) + 2 * h * D / a1 < 1
        if cond:
            forced += 1
            if not col: viol += 1
    # FT block count: integral of (p/a^3)^(1/3) over the band
    ftint = sum((p / a ** 3) ** (1 / 3) for a in range(z + 1, A + 1, max(1, (A - z) // 20000))) * max(1, (A - z) // 20000)
    area = h * math.log(A / z)
    out = dict(x0=x0, p=p, h=h, z=z, A=A, rows=A - z, shell=len(shell), area_pred=round(area, 1),
               edges=nedges, hull_ops=Stat.ops, carrying=len(carrying),
               gap_mean=round(sum(gaps) / max(1, len(gaps)), 1), gap_max=max(gaps) if gaps else 0,
               gap_zero=sum(1 for q in gaps if q == 0),
               ft_integral=round(ftint), edges_over_ft=round(nedges / ftint, 3),
               triples=triples, collinear=collinear, forced=forced, violations=viol,
               x13lnK=round((2 * p) ** (1 / 3) * math.log(A / z)))
    print(json.dumps(out)); sys.stdout.flush()
    return out

if __name__ == "__main__":
    for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
        for h in [int(s) for s in sys.argv[2].split(",")]:
            run(x0, h)
