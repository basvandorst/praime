import numpy as np, math
from math import gcd
TLO, THI = 20, 160
rows = []
for q in range(-THI-1, THI+2):
    for p in range(-THI-1, THI+2):
        n = q*q + p*p
        if n < TLO*TLO or n > THI*THI or gcd(abs(q), abs(p)) != 1: continue
        N = (q * pow(p % n, -1, n)) % n
        rows.append((q, p, n, N))
rows = np.array(rows, dtype=np.int64); q, p, n, N = rows.T
t = np.sqrt(n.astype(float))
def nrm(x): return np.abs(x - np.round(x))
best = np.full(len(t), 1.0); bk = np.zeros((len(t), 2), int)
for k1 in range(-2, 3):
    for k2 in range(-2, 3):
        if k2 == 0: continue
        d = nrm(k1*t + k2*N/t)
        upd = d < best; best[upd] = d[upd]; bk[upd] = (k1, k2)
pyth = nrm(t) < 1e-9; near = (np.minimum(np.abs(q), np.abs(p)) <= 3) & ~pyth
slow = (best < 1e-3) & ~pyth & ~near
print("slow directions", slow.sum(), "of", len(t))
for thr in (1e-3, 1e-4, 1e-5, 1e-6):
    print(" ||k.alpha|| < %g: %d" % (thr, (slow & (best < thr)).sum()))
# exact Pell structure: (A^2 + k2^2)/n a perfect square, A = k1 n + k2 N
A = bk[:, 0]*n + bk[:, 1]*N
M = (A*A + bk[:, 1]**2)
isint = (M % n == 0)
Mq = np.where(isint, M // np.maximum(n, 1), 0)
sq = np.round(np.sqrt(Mq.astype(float))).astype(np.int64)
pell = slow & isint & (sq*sq == Mq)
print(" exact Pell (M a square):", pell.sum(), "; their ||k.alpha|| median %.2e, max %.2e" % (np.median(best[pell]), best[pell].max()))
print(" periods 1/||k.alpha|| of the slow class: median %.3g, 10%% quantile %.3g" % (np.median(1/best[slow]), np.quantile(1/best[slow], 0.1)))
# fraction of slow directions by small q
mq = np.minimum(np.abs(q), np.abs(p))
for lo, hi in ((4, 6), (7, 10), (11, 20), (21, 200)):
    m = slow & (mq >= lo) & (mq <= hi)
    print(" min(|q|,|p|) in [%d,%d]: slow %d of %d directions" % (lo, hi, m.sum(), ((mq >= lo) & (mq <= hi)).sum()))

# frozen-configuration check at integer radii: k1 phi + k2 theta + k2 s phi + c = 0 mod 1 with
# c = r k2^2/(2 j n), j = sqrt(M/n);  and c = k2^2/(2 (k1 + k2 s) lambda) to leading order
for r in (20000, 20001, 33333):
    G = r*t; m0 = np.floor(G).astype(np.int64); phi = G - m0
    th = ((m0 % n) * N % n) / n
    s = N/n; lam = t**3/r
    k1, k2 = bk[:, 0], bk[:, 1]
    j = sq.astype(float)
    c = np.sign(A)*r*k2**2/(2*j*n)
    resid = nrm(k1*phi + k2*th + k2*s*phi + c)
    c2 = np.sign(A)*k2**2/(2*np.abs(k1 + k2*s)*lam)
    print("r=%d: resonant dirs: max residual of frozen relation %.2e (median %.2e); |c - c2| median %.2e" % (
        r, resid[pell].max(), np.median(resid[pell]), np.median(nrm(c[pell]-c2[pell]))))
