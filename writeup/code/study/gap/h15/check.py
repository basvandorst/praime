# independent check: window pair count by sympy divisors, vs both methods, 60 windows at 1e8 and 1e9
import random, sympy
from twoface import P_pure, P_two, icbrt
random.seed(7); bad = 0; n = 0
for x in (10**8, 10**9):
    for _ in range(30):
        p = random.randrange(x, 2*x); h = random.choice([3, 20, 100])
        b = sum(1 for m in range(p+1, p+h+1) for d in sympy.divisors(m) if d*d < m)
        for v in (P_pure(p, h), P_two(p, h, icbrt(2*p)), P_two(p, h, int(p**(5/12)))):
            n += 1; bad += (v != b)
print("check: comparisons", n, "failures", bad)
