"""Second check with plain integers: vertex residuals, hull correctness on random band points, shell identity, last-point rule."""
import sys, json, random
from math import isqrt, gcd
import numpy as np, gmpy2
for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
    d = np.load(f"verts_{x0}.npz"); a = [int(v) for v in d["a"]]; b = [int(v) for v in d["b"]]; r = [int(v) for v in d["r"]]
    p = int(gmpy2.next_prime(x0)); A = isqrt(p + 20); z = int(round(p ** 0.41))
    ok_r = all(ri == ai - (p % ai) and bi == p // ai + 1 for ai, bi, ri in zip(a, b, r))
    # hull correctness: no band point strictly below the polyline; sample 20000 columns
    rng = random.Random(7); bad = 0; import bisect
    for _ in range(20000):
        c = rng.randint(z + 1, A); y = p // c + 1
        i = bisect.bisect_right(a, c) - 1
        if i >= len(a) - 1: continue
        (x0_, y0), (x1, y1) = (a[i], b[i]), (a[i + 1], b[i + 1])
        # point below segment iff (x1-x0)*(y-y0) - (y1-y0)*(c-x0) < 0
        if (x1 - x0_) * (y - y0) - (y1 - y0) * (c - x0_) < 0: bad += 1
    shell = [c for c in range(z + 1, A + 1) if (p % c) + 20 >= c]
    ok_shell = sorted(ai for ai, ri in zip(a, r) if ri <= 20) == shell
    # last-point rule with plain ints
    viol = 0
    for i in range(len(a) - 1):
        dx, dy = a[i + 1] - a[i], b[i] - b[i + 1]; g = gcd(dx, dy); ex, ey = dx // g, dy // g
        an, bn = a[i + 1] + ex, b[i + 1] - ey
        if an <= A and an * bn - p > 0: viol += 1
    print(json.dumps(dict(x0=x0, residuals_ok=ok_r, points_below_hull=bad, shell_identity_ok=ok_shell, last_point_violations=viol, edges=len(a) - 1)))
