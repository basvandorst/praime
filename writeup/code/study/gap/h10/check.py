# Independent check, plain ints: (1) per-a mean 0 and variance {h/a}(1-{h/a}) of E_a over residues; (2) R3(1e6) by double loop; (3) slicing cost rule arithmetic.
from fractions import Fraction as F
import math
def frac(n, a): return F(n % a, a)
ok = True
for a in (7, 100, 9973):
    for h in (1, 10, 100):
        vals = [frac(r, a) - frac(r + h, a) for r in range(a)]
        mean = sum(vals) / a; var = sum(v * v for v in vals) / a - mean * mean
        t = F(h % a, a)
        ok &= (mean == 0) and (var == t * (1 - t))
print("per-a mean 0 and variance {h/a}(1-{h/a}):", ok)
x = 10**6
r3 = sum(1 for a in range(1, 101) for b in range(a, 1001) if a * b * b <= x)
print("R3(1e6) double loop:", r3, "(fibres.py: 13600)")
for p in (2, 3, 4):
    print("p =", p, "rows exponent 1-1/p =", 1 - 1 / p, " slicing cost exponent 1-4/(3p) =", 1 - 4 / (3 * p))
