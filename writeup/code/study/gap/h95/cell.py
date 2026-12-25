"""Frozen census and small-value counts in the cell n in [2000,2300], H = 600, as in h92 section 6."""
from math import gcd, isqrt
import mpmath as mp, json
mp.mp.dps = 40
dirs = []
for p in range(1, 60):
    for q in range(1, 60):
        n = p*p + q*q
        if 2000 <= n <= 2300 and gcd(p, q) == 1:
            dirs.append((p, q, n, (q * pow(p, -1, n)) % n))
H = 600; K = 6
def frozen(n, N, K):
    for k2 in range(0, K+1):
        for k1 in range(-K, K+1):
            if (k1, k2) == (0, 0): continue
            A = k1*n + k2*N; M = A*A + k2*k2
            if M % n == 0 and isqrt(M//n)**2 == M//n: return (k1, k2)
    return None
nf = sum(1 for p,q,n,N in dirs if frozen(n,N,K))
small = {}
for k in [(1,0),(0,1),(1,1),(1,-1)]:
    cnt = 0; cf = 0
    for p,q,n,N in dirs:
        A = k[0]*n + k[1]*N; d = abs(A/mp.sqrt(n) - mp.nint(A/mp.sqrt(n)))
        if d < mp.mpf(1)/H:
            cnt += 1
            M = A*A + k[1]**2
            if M % n == 0 and isqrt(M//n)**2 == M//n: cf += 1
    small[str(k)] = (cnt, cf)
out = dict(ndir=len(dirs), nfrozen_K6=nf, small_values=small, expected_uniform=2*len(dirs)/H)
print(json.dumps(out)); json.dump(out, open('cell.json','w'))
