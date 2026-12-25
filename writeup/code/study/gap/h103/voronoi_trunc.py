"""Truncated Voronoi series for Delta(Y) = D(Y) - Y log Y - (2 gamma - 1) Y - 1/4 against the exact value:
how many terms M pin the integer D(Y) (error < 1/2)?  Delta(Y) = Y^(1/4)/(pi sqrt 2) sum_n d(n) n^(-3/4) cos(4 pi sqrt(nY) - pi/4) + O(Y^(-1/4)).
"""
import numpy as np, sys
from math import pi, log, sqrt
gamma = 0.5772156649015329
def D_exact(Y):
    r = int(sqrt(Y))
    while r*r > Y: r -= 1
    while (r+1)*(r+1) <= Y: r += 1
    a = np.arange(1, r+1, dtype=np.int64)
    return int(2*np.sum(Y//a) - r*r)
def dvals(M):
    d = np.zeros(M+1, dtype=np.int64)
    for a in range(1, M+1): d[a::a] += 1
    return d[1:]
M = 10**6
d = dvals(M).astype(np.float64)
n = np.arange(1, M+1, dtype=np.float64)
for Y in (10**8 + 7, 10**8 + 123457, 10**9 + 7):
    Dex = D_exact(Y)
    main = Y*log(Y) + (2*gamma - 1)*Y + 0.25
    Delta = Dex - main
    terms = Y**0.25/(pi*sqrt(2)) * d * n**-0.75 * np.cos(4*pi*np.sqrt(n*Y) - pi/4)
    cs = np.cumsum(terms)
    print(f"Y={Y}: Delta_exact={Delta:.4f}")
    for m in (10**2, 10**3, 10**4, 10**5, 10**6):
        print(f"  M={m:>8}: partial={cs[m-1]:.4f} error={cs[m-1]-Delta:+.4f}  bound Y^(1/2)/M^(1/2)={sqrt(Y/m):.1f}")
