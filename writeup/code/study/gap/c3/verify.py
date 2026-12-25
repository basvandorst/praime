import sys, numpy as np, time
from lib import *
q = int(sys.argv[1]); N = int(sys.argv[2]); M = int(sys.argv[3])
t = time.time(); irr = irreducibles(q, N); print("q", q, "irreducibles per degree", [int(x.sum()) for x in irr[1:]], "%.1fs" % (time.time()-t))
gauss_ok = True
def mob(n): 
    r = 1; p = 2
    while p*p <= n:
        if n % p == 0:
            n //= p
            if n % p == 0: return 0
            r = -r
        p += 1
    return -r if n > 1 else r
for n in range(1, N+1):
    g = sum(mob(n//d) * q**d for d in range(1, n+1) if n % d == 0) // n
    gauss_ok &= (g == irr[n].sum())
print("Gauss formula ok:", gauss_ok)
checks = fails = 0
for m in range(1, M+1):
    G = GA(q, m)
    for n in range(max(m, 2), N+1):
        Pi, Ps = G.pi(n)
        direct = np.bincount(classes(q, n, m)[irr[n]], minlength=G.N)   # one entry per interval I(g, k), k = n - m
        checks += G.N; fails += int((direct != Pi[n]).sum())
    print("m", m, "cumulative interval checks", checks, "failures", fails, "%.1fs" % (time.time()-t), flush=True)
