import random
import sys
from gfq import Field

r = int(sys.argv[1])
seed = int(sys.argv[2])
n = int(sys.argv[3])
F = Field(r)
rng = random.Random(seed)
rows = []
while len(rows) < n:
    d = rng.choice([4, 6, 8, 10, 12])
    L = F.rand_L(rng, d)
    if F.deg(F.deriv(L)) < 0:
        continue
    c, a, R, FF = F.chi_b0(L)
    A = F.psqrt(F.deriv(L))
    G = F.psqrt(F.add(L, F.mul(F.mono(1, 1), F.sq(A))))
    lc = F.coeffs(L)
    rows.append((d, a, c, F.lam(L), F.lam(G), F.lam(A), F.chi(lc[d - 1]), 4 * a + 2 > d, "".join(map(str, lc))))
for row in rows:
    print(*row)
