import math, random, time
from twoface import P_two, P_pure, Stat, F_hull
from math import isqrt
x = 10**12; random.seed(5); ps = [random.randrange(x, x + x//10) for _ in range(3)]; h = 28
for ex in (1/3, 0.36, 0.38, 0.40, 0.42, 0.44, 0.46, 0.48, 0.5):
    ops = 0
    for p in ps:
        Stat.ops = 0; P_two(p, h, int(p**ex)); ops += Stat.ops
    print("z = x^%.2f  ops/x^(1/3) = %.2f" % (ex, ops/3/x**(1/3)))
# band cost per e-fold of a: hull ops over (A/e^(j+1), A/e^j]
p = ps[0]; A = isqrt(p); Y = p
print("band hull ops per e-fold of a (x = 1e12), compare (2x)^(1/3) = %.0f:" % ((2*x)**(1/3)))
hi = A
for j in range(6):
    lo = int(hi / math.e)
    Stat.ops = 0; F_hull(Y, lo + 1, hi); print("  a in (%d, %d]: ops %d" % (lo, hi, Stat.ops)); hi = lo
