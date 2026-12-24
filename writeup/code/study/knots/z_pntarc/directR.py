# Direct near-field remainder R = E[V_k] - E[diag_k] over all moduli of the peak band (stride s), per class. argv: x1 x2 stride
import numpy as np, math, sys, time
from sympy import primerange
import sys; sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots/z_primedual'); from common import *
x1, x2, stride = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
xc = (x1 * x2) ** 0.5
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
isp = np.zeros(x2 + 1, dtype=bool); isp[primes] = True
spf = spf_sieve(int(2.2 * xc) + 4)
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
t0 = time.time()
for cls in (1, 3):
    kk = ks[ks % 4 == cls][::stride]
    V = np.zeros(len(kk)); D = np.zeros(len(kk))
    for i, k in enumerate(kk):
        k = int(k)
        S = int(jacobi_col(k, primes, spf).astype(np.int64).sum()); V[i] = (S * S - P) / P
        q = 2 * k - primes; ok = (q >= x1) & (q < x2); C = int(isp[q[ok]].sum())
        D[i] = ((C if cls == 1 else -C) - (2 * P * P / k if cls == 1 else 0.0)) / P
    R = V - D; se = lambda a: a.std() / math.sqrt(len(a))
    print(f"[{x1},{x2}) class {cls}: {len(kk)} k | P={P} | V = {V.mean():+.4f} ± {se(V):.4f} | diag = {D.mean():+.4f} ± {se(D):.4f} | R = {R.mean():+.4f} ± {se(R):.4f} | t={time.time()-t0:.0f}s", flush=True)
