# HL inputs per window and class for the synthesis (no Legendre symbol of a prime is computed):
# Q = F_HL E[B^2]/P (square-family own term, family rule with centred residue +-m^2), C_HL = HL folded Goldbach count (p in window,
# 2k - p prime in window), P = prime count. argv: XC tag.  60 moduli per class, averaged.
import numpy as np, math, sys, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, factor, odd_squarefree
from sympy import primerange, factorint
XC = int(sys.argv[1]); tag = sys.argv[2]
A = [0.1, 0.3, 0.5, 1.0, 2.0]; WIN = [("a%.1f" % a, a) for a in A] + [("L", None)]
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
top = int(4.2 * XC) + 20
primes = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
F_HL = 1.0
for q in primerange(5, 200000):
    if q % 4 == 1: F_HL *= 1 + 1 / (q - 1) ** 2
C2 = 0.6601618158468696
def sing(n):
    r = 2 * C2
    for q in factorint(int(n)):
        if q > 2: r *= (q - 1) / (q - 2)
    return r
def bounds(k, name, a):
    if name == "L": return 0, 4 * k
    return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
out = {}
for name, a in WIN:
    for cls in (1, 3):
        kk = ks_all[ks_all % 4 == cls]; kk = kk[np.linspace(0, len(kk) - 1, 60).astype(int)]
        Bs, Ns, Ps, Cs = [], [], [], []
        for k in kk:
            k = int(k); x1, x2 = bounds(k, name, a); chim1 = 1 if cls == 1 else -1
            pw = primes[(primes >= x1) & (primes < x2)]; P = len(pw); Ps.append(P)
            qq = 2 * k - pw; ok = (qq >= max(x1, 5)) & (qq < x2)
            Cs.append(sing(2 * k) * (1.0 / np.log(qq[ok])).sum() if ok.any() else 0.0)
            B = 0.0; N = 0.0; mmax = math.isqrt(k // 2)
            for m in range(1, mmax + 1):
                for sgn in (+1, -1):
                    r = sgn * m * m
                    tmin = -((-(x1 - r)) // k); tmax = (x2 - 1 - r) // k
                    for t in range(tmin, tmax + 1):
                        p = t * k + r
                        if t != 0 and p >= 5 and p % 4 == 1 and x1 <= p < x2:
                            d = 2.0 / math.log(p); N += d; B += d * (1 if sgn > 0 else chim1)
            Bs.append(B); Ns.append(N)
        P = float(np.mean(Ps))
        out[f"{name}|{cls}"] = dict(P=P, Q=float(F_HL * np.mean(np.array(Bs) ** 2) / P), B=float(np.mean(Bs)), N=float(np.mean(Ns)), C_HL=float(np.mean(Cs)))
        print(name, cls, {k_: round(v, 4) for k_, v in out[f"{name}|{cls}"].items()}, flush=True)
json.dump(out, open(f"hl_{tag}.json", "w"), indent=1)
