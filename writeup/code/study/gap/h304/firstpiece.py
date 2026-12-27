import sys, json, statistics, random
sys.path.insert(0, ".")
from vlib import *
from fractions import Fraction

def ratio_first_vs_band(Y, nb=60):
    X = isqrt(Y); c = Y - X*X
    l0 = ell_of(Y, X); p0 = piece(Y, X, Mop(l0))
    r0 = Fraction(p0["absS"], l0)
    xs = [X + 1 + (i*(X-1))//(nb-1) for i in range(nb)]
    rs = []
    for x0 in sorted(set(xs)):
        l = ell_of(Y, x0); p = piece(Y, x0, Mop(l))
        rs.append(Fraction(p["absS"], l))
    med = statistics.median(rs)
    return c, float(r0), float(med), float(r0/med)

print("Y                       c=Y-isqrt(Y)^2   first |S|/l   band med   ratio")
rows = []
for Y in (10**8, 10**10, 10**12):
    c, a, m, t = ratio_first_vs_band(Y)
    rows.append(dict(Y=Y, kind="10^2k (perfect square)", c=c, first=a, med=m, times=t))
    print("%-22d %-16d %.5f      %.5f    %.2fx   [10^2k]" % (Y, c, a, m, t))
random.seed(20261227)
for _ in range(4):
    Y = random.randrange(10**12, 10**13)
    c, a, m, t = ratio_first_vs_band(Y)
    rows.append(dict(Y=Y, kind="random", c=c, first=a, med=m, times=t))
    print("%-22d %-16d %.5f      %.5f    %.2fx   [random]" % (Y, c, a, m, t))
# a square and a square+1 at the same size, as the controlled pair
S = 2236067
for Y, tag in ((S*S, "square"), (S*S + 1, "square+1")):
    c, a, m, t = ratio_first_vs_band(Y)
    rows.append(dict(Y=Y, kind=tag, c=c, first=a, med=m, times=t))
    print("%-22d %-16d %.5f      %.5f    %.2fx   [%s]" % (Y, c, a, m, t, tag))
json.dump(rows, open("firstpiece.json", "w"), indent=1)
