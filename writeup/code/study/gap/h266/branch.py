"""P5/P6: how many distinct Farey rationals does one exchange step need per block?
Also: what does CHOOSING a/q cost (strong vs weak circularity)?"""
import json, random
from fractions import Fraction
from math import isqrt, gcd

def best_frac(num, den, K):
    """best rational approx p/q, q<=K, to num/den, by continued fractions. Exact integers."""
    return Fraction(num, den).limit_denominator(K)

def run(Y, label):
    K0 = int(1.1447 * round(Y**(1/6.0)))
    X = isqrt(Y)//2
    cells = set(); ks = []
    ops = 0
    for x in range(X+1, 2*X+1):
        # frac(Y/x^2) as an exact rational
        num = Y % (x*x); den = x*x
        fr = best_frac(num, den, K0); ops += 1
        cells.add((fr.denominator, fr.numerator)); ks.append(fr.denominator)
    n = 2*X - X
    return dict(label=label, Y=Y, K0=K0, X=X, block=n, distinct_cells=len(cells),
                cells_per_x=len(cells)/n, max_k=max(ks), mean_k=sum(ks)/len(ks),
                cells_over_K0=len(cells)/K0)

res = []
for Y, lab in [(10**8,"1e8"), (10**9,"1e9"), (10**10,"1e10")]:
    r = run(Y, lab); res.append(r); print(r)
random.seed(43)
Yr = random.randrange(10**10, 2*10**10)
r = run(Yr, "random~1e10"); res.append(r); print(r)
json.dump(res, open("branch.json","w"), indent=1)
for r in res:
    print(f'  {r["label"]}: distinct cells {r["distinct_cells"]} = {r["cells_over_K0"]:.3f} K0 (K0={r["K0"]}), block {r["block"]}')
