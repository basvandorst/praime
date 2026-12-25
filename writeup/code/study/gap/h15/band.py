import math, random
from hull import hull_count, hyperbola, Stat
from math import isqrt
for e in (10, 12):
    Y = 10**e + 12345; A = isqrt(Y)
    print("Y = 1e%d, (2Y)^(1/3) = %d" % (e, round((2*Y)**(1/3))))
    hi = A
    for j in range(8):
        lo = max(int(hi / math.e), 1)
        Stat.ops = 0; Stat.direct = 0
        fl, ins, st = hyperbola(Y); hull_count(lo + 1, hi, fl, ins, st)
        print("  a in (%d, %d]: cols %d hull-ops %d direct-cols %d" % (lo, hi, hi - lo, Stat.ops, Stat.direct)); hi = lo
    Stat.ops = 0; Stat.direct = 0
    xmin = 2 * round((2*Y)**(1/3)) + 1
    hull_count(xmin, A, fl, ins, st)
    print("  full hull from %d to %d: hull-ops %d direct-cols %d" % (xmin, A, Stat.ops, Stat.direct))
