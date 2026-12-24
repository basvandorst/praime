# Measured V_A(r) with the Gaussian log-window (same as va_zeros.py), all odd squarefree k up to 9 xc, prime bootstrap.
import math, json, numpy as np
from sympy import primerange
SIG = 0.1; xc = 27712.8; x1, x2 = int(xc * math.exp(-3.5 * SIG)), int(xc * math.exp(3.5 * SIG)) + 1
def w(x): x = np.asarray(x, float); return np.exp(-0.5 * ((np.log(x) - math.log(xc)) / SIG) ** 2)
primes = np.array(list(primerange(x1, x2))); wp = w(primes); N = len(primes)
KMAX = int(9.0 * xc) + 1; kall = np.arange(3, KMAX, 2); sf = np.ones(len(kall), bool)
for d in range(3, int(math.isqrt(KMAX)) + 1, 2): sf[(d * d - 3) // 2::d * d] = False
kall = kall[sf]; kstar = np.where(kall % 4 == 1, kall, -kall)
A = np.zeros(len(kall)); P = np.zeros(len(kall)); rng = np.random.default_rng(7); B = 200
Wb = rng.multinomial(N, np.ones(N) / N, size=B).astype(float)  # bootstrap multiplicities
Ab = np.zeros((B, len(kall))); Pb = np.zeros((B, len(kall)))
CH = 8000
for s in range(0, len(kall), CH):
    ks = kstar[s:s + CH]; chi = np.zeros((N, len(ks)), np.int8)
    for i, p in enumerate(primes):
        p = int(p); t = np.zeros(p, np.int8); t[(np.arange(1, p) ** 2) % p] = 1; t[t == 0] = -1; t[0] = 0
        chi[i] = t[ks % p]
    chif = chi.astype(float); nz = (chi != 0).astype(float)
    A[s:s + CH] = wp @ chif; P[s:s + CH] = (wp ** 2) @ nz
    Ab[:, s:s + CH] = (Wb * wp) @ chif; Pb[:, s:s + CH] = (Wb ** 2 * wp ** 2) @ nz
r = kall / xc; edges = np.geomspace(0.02, 9.0, 25); out = []
print('cell [%d,%d) N=%d sumw2=%.1f' % (x1, x2, N, (wp ** 2).sum()))
print(' bin            n     V_A     se_boot   se_kspread')
for i in range(len(edges) - 1):
    m = (r >= edges[i]) & (r < edges[i + 1]); v = (A[m] ** 2 - P[m]) / P[m]
    vb = ((Ab[:, m] ** 2 - Pb[:, m]) / Pb[:, m]).mean(1)
    out.append(dict(lo=edges[i], hi=edges[i + 1], n=int(m.sum()), VA=float(v.mean()), se_boot=float(vb.std()), se_k=float(v.std() / math.sqrt(m.sum()))))
    print(' [%.3f,%.3f) %6d  %+.4f  %.4f  %.4f' % (edges[i], edges[i + 1], m.sum(), v.mean(), vb.std(), v.std() / math.sqrt(m.sum())))
json.dump(out, open('va_measure_s0.10.json', 'w'))
