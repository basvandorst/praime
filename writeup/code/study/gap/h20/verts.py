"""True hull vertices (consecutive collinear steps merged) over the band, against the FT integral and x^(1/3) ln K."""
import sys, json, math
from math import isqrt
import gmpy2
from hull import Stat
from walk import hull_edges
for x0 in [int(float(s)) for s in sys.argv[1].split(",")]:
    p = int(gmpy2.next_prime(x0)); h = 20; A = isqrt(p + h); z = int(round(p ** 0.41))
    Stat.ops = 0
    verts, xend = hull_edges(z + 1, A, p + h)
    steps = len(verts) - 1
    true = 0; lens = []
    i = 0
    while i < steps:
        dx, dy = verts[i][0] - verts[i + 1][0], verts[i + 1][1] - verts[i][1]
        j = i + 1
        while j < steps and (verts[j][0] - verts[j + 1][0], verts[j + 1][1] - verts[j][1]) == (dx, dy): j += 1
        true += 1; lens.append(j - i); i = j
    ft = sum((p / a ** 3) ** (1 / 3) for a in range(z + 1, A + 1, max(1, (A - z) // 20000))) * max(1, (A - z) // 20000)
    print(json.dumps(dict(x0=x0, p=p, steps=steps, true_vertices=true, mean_lattice_len=round(steps / true, 3),
          ft_integral=round(ft), true_over_ft=round(true / ft, 3), steps_over_ft=round(steps / ft, 3),
          ops=Stat.ops, ops_over_x13lnK=round(Stat.ops / ((2 * p) ** (1 / 3) * math.log(A / z)), 2))))
    sys.stdout.flush()
