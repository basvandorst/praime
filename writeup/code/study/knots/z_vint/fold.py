# Prime weight: exact zero-mode/folding identity  (4/k) sum_{m=1}^{(k-1)/2} X(m)^2 = P + chi(-1) C_k - 2P^2/k [even],
# C_k = #{p in cell: 2k - p in cell}, against the direct near field V = E[S^2 - P]/P, and C_k against Hardy-Littlewood:
# C_HL(k) = sum_{p in cell, 2k - p in cell} S(2k)/log(2k - p),  S(n) = 2 C_2 prod_{q | n, q > 2} (q-1)/(q-2).
# argv: x1 x2
import numpy as np, math, sys
from sympy import primerange
from common import *
x1, x2 = int(sys.argv[1]), int(sys.argv[2])
xc, js = cell(x1, x2)
primes = np.array([p for p in primerange(x1, x2) if p % 4 == 1], dtype=np.int64); P = len(primes)
isp = np.zeros(x2 + 1, dtype=bool); isp[primes] = True
spf = spf_sieve(int(2.2 * xc) + 4)
C2 = 0.6601618158468696
def sing(n, spf):
    r = 2 * C2
    for q in factor(n, spf):
        if q > 2: r *= (q - 1) / (q - 2)
    return r
ks = odd_squarefree(int(0.9 * xc), int(1.1 * xc), spf)
for cls in (1, 3):
    kk = ks[ks % 4 == cls]
    V = np.zeros(len(kk)); C = np.zeros(len(kk)); CH = np.zeros(len(kk))
    for i, k in enumerate(kk):
        k = int(k)
        S = jacobi_col(k, primes, spf).astype(np.int64).sum(); V[i] = (S * S - P) / P
        q = 2 * k - primes; ok = (q >= x1) & (q < x2)
        C[i] = isp[q[ok]].sum()
        CH[i] = sing(2 * k, spf) * (1.0 / np.log(q[ok])).sum() if ok.any() else 0.0
    sgn = 1 if cls == 1 else -1
    base = (sgn * C - (2 * P * P / k if cls == 1 else 0.0)) / P
    baseH = (sgn * CH - (2 * P * P / k if cls == 1 else 0.0)) / P
    R = V - base
    se = lambda a: a.std() / math.sqrt(len(a))
    print(f"[{x1},{x2}) class {cls}: {len(kk)} k | V = {V.mean():+.4f} ± {se(V):.4f} | E[C]/P = {C.mean()/P:.4f} ± {se(C)/P:.4f} | E[C_HL]/P = {CH.mean()/P:.4f} (ratio {C.mean()/CH.mean():.4f}) | 2P/k = {2*P/kk.mean():.4f}")
    print(f"    base (chi(-1) C - 2P^2/k)/P = {base.mean():+.4f} | base with C_HL = {baseH.mean():+.4f} | remainder R = V - base = {R.mean():+.4f} ± {se(R):.4f}")
