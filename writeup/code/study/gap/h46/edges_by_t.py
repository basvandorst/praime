"""Where in t = |v| (i.e. in lambda = t^3 / r) do integer radii lose edges?  Histogram of the hull edge
normals' lengths t for integer radii and for random real radii in the same range, per radius."""
import sys, json, math, random
from math import isqrt, gcd
sys.path.insert(0, '.')
from hull_dirs import upper_hull

def edge_ts(S):
    xmax = isqrt(S) // 4
    up = [(x, isqrt(S - 16*x*x) // 4) for x in range(-xmax, xmax+1)]
    U = upper_hull(up)
    shared = 1 if up[-1][1] == 0 else 0
    ts = []
    for a, b in zip(U, U[1:]):
        dx = b[0]-a[0]; dy = b[1]-a[1]
        g = gcd(dx, abs(dy)); n = (dx//g)**2 + (dy//g)**2
        ts.append(math.sqrt(n))
    ts = ts * 2
    ts += [1.0] * (2*(1 - shared))
    return ts

if __name__ == '__main__':
    R = int(sys.argv[1]); nrad = int(sys.argv[2])
    edges = [math.exp(x/8) for x in range(0, 60)]   # t-bin edges, 1 .. e^(59/8)
    def hist(tlist):
        h = [0]*len(edges)
        for t in tlist:
            i = 0
            while i+1 < len(edges) and edges[i+1] <= t: i += 1
            h[i] += 1
        return h
    out = {}
    for kind in ('int', 'rnd'):
        rng = random.Random(7)
        H = [0]*len(edges); tot = 0; pyth = 0
        for j in range(nrad):
            if kind == 'int':
                r = R + j; S = 16*r*r
            else:
                S = rng.randrange(16*R*R, 16*(R+nrad)**2); r = math.sqrt(S)/4
            ts = edge_ts(S)
            h = hist(ts)
            H = [a+b for a, b in zip(H, h)]
            tot += len(ts)
            pyth += sum(1 for t in ts if abs(t-round(t)) < 1e-9)
        out[kind] = dict(hist=H, total=tot, pyth=pyth, nrad=nrad)
    out['bin_edges'] = edges
    out['R'] = R
    print("bin_lo  lambda_lo  int/rad  rnd/rad  ratio")
    for i, lo in enumerate(edges):
        a = out['int']['hist'][i]/nrad; b = out['rnd']['hist'][i]/nrad
        if a + b > 0.5:
            print("%7.2f %8.3f %8.2f %8.2f %7.3f" % (lo, lo**3/R, a, b, a/b if b else float('nan')))
    print("totals per radius:", out['int']['total']/nrad, out['rnd']['total']/nrad)
    with open('edges_by_t_%d.json' % R, 'w') as fh:
        json.dump(out, fh)
