import math
from hull import hull_count, hyperbola, Stat
from math import isqrt
for e in (10, 12):
    Y = 10**e + 12345; A = isqrt(Y); fl, ins, st = hyperbola(Y)
    print("Y = 1e%d, (2Y)^(1/3) = %d; cumulative hull ops walking down from sqrt = %d" % (e, round((2*Y)**(1/3)), A))
    prev = 0
    for j in range(1, 9):
        lo = int(A / math.e**j)
        if lo < 2 * (2*Y)**(1/3): break
        Stat.ops = 0; Stat.direct = 0; hull_count(lo + 1, A, fl, ins, st)
        print("  down to a = %8d (e^-%d): cum ops %7d  this e-fold %7d  direct %d  ratio to (2Y)^(1/3): %.2f" % (lo, j, Stat.ops, Stat.ops - prev, Stat.direct, (Stat.ops - prev)/(2*Y)**(1/3)))
        prev = Stat.ops
