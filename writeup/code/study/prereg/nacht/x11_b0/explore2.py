import random
import sys
from gfq import Field

r = int(sys.argv[1])
seed = int(sys.argv[2])
n = int(sys.argv[3])
ds = [int(x) for x in sys.argv[4].split(",")]
F = Field(r)
rng = random.Random(seed)
cnt = 0
while cnt < n:
    d = rng.choice(ds)
    cs = [rng.randrange(F.q) for _ in range(d - 1)] + [rng.randrange(1, F.q), 1]
    L = F.from_coeffs(cs)
    c, a, R, FF = F.chi_b0(L)
    if a != d // 2 - 1:
        continue
    cnt += 1
    l1, l2, l3 = cs[d - 1], cs[d - 2], cs[d - 3]
    iv = F.inv[l1]
    print(d, c, l1, l2, l3, F.chi(F.mt[l2][F.mt[iv][iv]]), F.chi(F.mt[l3][F.mt[iv][F.mt[iv][iv]]]))
