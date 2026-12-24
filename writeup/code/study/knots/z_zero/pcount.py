# Prime counts P per window and class (PNT-level input: counts only, no symbols). argv: XC tag
import numpy as np, math, sys, json
sys.path.insert(0, "/home/bas/praime/writeup/code/study/knots/z_vint")
from common import spf_sieve, odd_squarefree
from sympy import primerange
XC = int(sys.argv[1]); tag = sys.argv[2]
A = [0.1, 0.3, 0.5, 1.0, 2.0]; WIN = [("a%.1f" % a, a) for a in A] + [("L", None)]
spf = spf_sieve(int(1.06 * XC) + 2); ks_all = odd_squarefree(int(0.95 * XC), int(1.05 * XC), spf)
top = int(4.2 * XC) + 20
primes = np.array([p for p in primerange(5, top) if p % 4 == 1], dtype=np.int64)
out = {}
for name, a in WIN:
    for cls in (1, 3):
        kk = ks_all[ks_all % 4 == cls]
        if name == "L": x1 = np.zeros(len(kk)); x2 = 4 * kk
        else: x1 = np.ceil(kk * (1 - a / 2)); x2 = np.ceil(kk * (1 + a / 2))
        P = (np.searchsorted(primes, x2) - np.searchsorted(primes, x1)).mean()
        out[f"{name}|{cls}"] = {"P": float(P)}
json.dump(out, open(f"P_{tag}.json", "w"), indent=1); print(out)
