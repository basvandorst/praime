# HL square-family term for all windows with the correct family rule: a prime p in W belongs to the deterministic core-1 family
# when its centred residue r = (p - k) mod k in (-k/2, k/2] is +-m^2 (m >= 1); symbol = +1 for r = +m^2, chi(-1) for r = -m^2.
# Expected signed count B = sum_f s_f E N_f (PNT density 2/ln p for p = 1 mod 4 among j = 1 mod 4), Q = F_HL B^2 / P.
import numpy as np, math, json, sys
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, odd_squarefree
from sympy import primerange
XC = 350000; A = [0.1, 0.2, 0.3, 0.5, 1.0, 1.5, 2.0]; WIN = [("a%.1f" % a, a) for a in A] + [("L", None)]
spf = spf_sieve(int(1.06 * XC) + 2)
ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
F_HL = 1.0
for q in primerange(5, 200000):
    if q % 4 == 1: F_HL *= 1 + 1 / (q - 1) ** 2
pred = json.load(open("pred.json"))
def bounds(k, name, a):
    if name == "L": return 0, 4 * k
    return int(math.ceil(k * (1 - a / 2))), int(math.ceil(k * (1 + a / 2)))
for name, a in WIN:
    for cls in (1, 3):
        kk = ks_all[ks_all % 4 == cls]; kk = kk[np.linspace(0, len(kk) - 1, 60).astype(int)]
        Bs = []; Ns = []
        for k in kk:
            k = int(k); x1, x2 = bounds(k, name, a); chim1 = 1 if cls == 1 else -1
            B = 0.0; N = 0.0
            mmax = math.isqrt(k // 2)
            for m in range(1, mmax + 1):
                for sgn in (+1, -1):
                    r = sgn * m * m
                    # primes p = t k + r in [x1, x2), p = 1 mod 4, p >= 5
                    tmin = -((-(x1 - r)) // k); tmax = (x2 - 1 - r) // k
                    for t in range(tmin, tmax + 1):
                        p = t * k + r
                        if t != 0 and p >= 5 and p % 4 == 1 and p >= x1 and p < x2:
                            d = 2.0 / math.log(p); N += d; B += d * (1 if sgn > 0 else chim1)
            Bs.append(B); Ns.append(N)
        P = pred["windows"][f"{name}|{cls}"]["P"]
        Q = F_HL * np.mean(np.array(Bs) ** 2) / P
        pred["windows"][f"{name}|{cls}"]["Q"] = float(Q); pred["windows"][f"{name}|{cls}"]["B_HL"] = float(np.mean(Bs)); pred["windows"][f"{name}|{cls}"]["N_HL"] = float(np.mean(Ns))
        print(f"{name} class {cls}: E N_fam={np.mean(Ns):.2f} E B={np.mean(Bs):+.2f} Q={Q:+.4f}")
json.dump(pred, open("pred.json", "w"), indent=1)
