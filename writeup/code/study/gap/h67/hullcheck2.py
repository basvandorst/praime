import sys, math, numpy as np
from math import isqrt, gcd
N = int(sys.argv[1])
def icbrt(n):
    r = round(n**(1/3))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r
xmin = 2*icbrt(2*N) + 1; A = isqrt(N)
xs = np.arange(xmin, A+1, dtype=np.int64); ys = N // xs
hx = []; hy = []
for x, y in zip(xs.tolist(), ys.tolist()):
    while len(hx) >= 2 and (hx[-1]-hx[-2])*(y-hy[-2]) - (hy[-1]-hy[-2])*(x-hx[-2]) <= 0:
        hx.pop(); hy.pop()
    hx.append(x); hy.append(y)
V = len(hx)
hx = np.array(hx); hy = np.array(hy)
B = int(np.gcd(np.diff(hx), np.abs(np.diff(hy))).sum())
print(f"N={N} V={V} edges={V-1} B={B} B/edge={B/(V-1):.3f}")
