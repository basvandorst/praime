# Square-core resonance model for V_A(r): exact decomposition of the pair term per k into
# pairs whose shifts n = p - k, n' = p' - k have nn' = +square (contribute +1), -square (contribute sign(k*)),
# and the rest (chi_k(c), c != +-1).  R(k) = deterministic part / P_k.  Compare bin by bin with V_A (va_measure.py setup).
import math, sys, json, numpy as np
from sympy import primerange
xc = float(sys.argv[1]) if len(sys.argv) > 1 else 27712.8
SIG = 0.1; x1, x2 = int(xc * math.exp(-3.5 * SIG)), int(xc * math.exp(3.5 * SIG)) + 1
def w(x): x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); N = len(primes)
RMIN = float(sys.argv[2]) if len(sys.argv) > 2 else 0.255
KMAX = int(9.0 * xc) + 1; kall = np.arange(3, KMAX, 2); sf = np.ones(len(kall), bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
kall = kall[sf]; kall = kall[kall >= RMIN * xc]; sgn = np.where(kall % 4 == 1, 1, -1)
# squarefree core table up to LIM
LIM = KMAX + x2 + 10
core = np.arange(LIM, dtype=np.int64)
for q in range(2, int(math.isqrt(LIM)) + 1):
    q2 = q * q
    idx = np.arange(q2, LIM, q2)
    while True:
        m = core[idx] % q2 == 0
        if not m.any(): break
        core[idx[m]] //= q2
        idx = idx[m]
# core[n] is now the squarefree part of n (n >= 1)
Rdet = np.zeros(len(kall)); Rsq = np.zeros(len(kall)); Rneg = np.zeros(len(kall)); Pk = np.zeros(len(kall))
for j, k in enumerate(kall):
    n = primes - k
    ok = n != 0
    # primes dividing k: p | k -> chi = 0; p prime > x1 > sqrt(KMAX)? not nec.; check
    ok &= (k % primes) != 0
    nn = n[ok]; ww = wp[ok]
    c = core[np.abs(nn)]
    pos = nn > 0
    cs, inv = np.unique(c, return_inverse=True)
    Wp = np.bincount(inv[pos], weights=ww[pos], minlength=len(cs))
    Wn = np.bincount(inv[~pos], weights=ww[~pos], minlength=len(cs))
    sq = (Wp ** 2).sum() + (Wn ** 2).sum() - (ww ** 2).sum()  # ordered pairs with nn' = +square
    neg = 2.0 * (Wp * Wn).sum()                                  # ordered pairs with nn' = -square
    Pk[j] = (ww ** 2).sum(); Rsq[j] = sq; Rneg[j] = neg; Rdet[j] = sq + sgn[j] * neg
r = kall / xc; edges = np.geomspace(0.02, 9.0, 25); out = []
print('cell [%d,%d) N=%d P0=%.1f  columns: bin n R_total R_square R_negsq(signed)' % (x1, x2, N, (wp ** 2).sum()))
for i in range(len(edges) - 1):
    m = (r >= edges[i]) & (r < edges[i + 1])
    if m.sum() == 0: continue
    v = (Rdet[m] / Pk[m]); vs = Rsq[m] / Pk[m]; vn = (sgn[m] * Rneg[m]) / Pk[m]
    out.append(dict(lo=edges[i], hi=edges[i + 1], n=int(m.sum()), R=float(v.mean()), Rsq=float(vs.mean()), Rneg=float(vn.mean()), se=float(v.std() / math.sqrt(m.sum()))))
    print(' [%.3f,%.3f) %6d  %+.4f  %+.4f  %+.4f   se %.4f' % (edges[i], edges[i + 1], m.sum(), v.mean(), vs.mean(), vn.mean(), v.std() / math.sqrt(m.sum())))
json.dump(out, open('resonance_xc%d.json' % int(xc), 'w'))
