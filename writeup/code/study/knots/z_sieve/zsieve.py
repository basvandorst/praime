import numpy as np, sympy, math
from sympy import primerange, isprime, jacobi_symbol
def T(N):
    K = int(math.isqrt(N)); s = 0
    for k in range(1, K + 1, 2):
        if sympy.factorint(k) and any(e > 1 for e in sympy.factorint(k).values()): continue
        s += jacobi_symbol(k, N)
    return s
def stats(vals):
    v = np.array(vals, float); return v.mean(), v.std(ddof=1) / math.sqrt(len(v)), len(v)
for p in [13, 17, 29]:
    ps = [x for x in primerange(p**3, 2 * p**3) if x % 4 == 1 and x != p]
    m, se, n = stats([T(p * x) for x in ps]); print('p=%d small factor: n=%d mean T = %.3f +- %.3f' % (p, n, m, se), flush=True)
    lo, hi = math.isqrt(p**4) + 1, math.isqrt(2 * p**4)
    qs = [x for x in primerange(lo, hi) if x % 4 == 1]
    pairs = [(a, b) for i, a in enumerate(qs) for b in qs[i + 1:]]
    import random; random.seed(1); pairs = random.sample(pairs, min(len(pairs), 400))
    m2, se2, n2 = stats([T(a * b) for a, b in pairs]); print('p=%d control (p~p\'): n=%d mean T = %.3f +- %.3f' % (p, n2, m2, se2), flush=True)
p = 13; ps = [x for x in primerange(p**5, 2 * p**5) if x % 4 == 1][:300]
vals = [T(p * x) for x in ps]; m, se, n = stats(vals)
extra = np.mean([sum(jacobi_symbol(k, p * x) for k in [3, 5] if k * p * p <= math.isqrt(p * x)) for x in ps])
print('p=13 p\' in [p^5, 2p^5]: n=%d mean T = %.3f +- %.3f ; predicted 1 + %.3f' % (n, m, se, extra), flush=True)
