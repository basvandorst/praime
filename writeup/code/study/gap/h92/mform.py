"""Reformulation: ||k.alpha_v|| is a function of the INTEGER M_v = ((k1 n + k2 N)^2 + k2^2)/n = k1^2 n + 2 k1 k2 N + k2^2 w,
w = (N^2 + 1)/n (integer since N^2 = -1 mod n). alpha_v = sqrt(M_v - k2^2/n). Frozen iff M_v is a perfect square.
Check integrality and the identity on the shell T in [200, 400] (all primitive v), and the distribution of sqrt(w) mod 1
(mode (0,1)) and of sqrt(M_v) mod 1 for (1,1): star discrepancy vs uniform, with the frozen directions removed.
"""
import math, json
from math import gcd, isqrt
import numpy as np
TLO, THI = 200, 400
vals = {(0,1): [], (1,1): [], (1,0): []}
nd = 0; nfro = 0; bad = 0
for q in range(1, THI + 1):
    for p in range(1, THI + 1):
        n = p*p + q*q
        if n < TLO*TLO or n > THI*THI or gcd(p, q) != 1: continue
        N = (q * pow(p, -1, n)) % n
        w, rem = divmod(N*N + 1, n); assert rem == 0
        nd += 1
        for k in vals:
            k1, k2 = k
            M = k1*k1*n + 2*k1*k2*N + k2*k2*w
            A = k1*n + k2*N
            assert (A*A + k2*k2) == M*n
            al = A / math.sqrt(n)
            d1 = min(al % 1, 1 - al % 1)
            al2 = math.sqrt(M - k2*k2/n) if M - k2*k2/n > 0 else 0.0
            if abs(al2 - abs(al)) > 1e-6 * max(1, abs(al)): bad += 1
            sq = isqrt(M)
            if sq*sq == M:
                if k == (0,1): nfro += 1
                continue
            vals[k].append(math.sqrt(M) % 1.0)
print("directions", nd, "frozen for (0,1):", nfro, "identity failures:", bad)
out = {}
for k, v in vals.items():
    v = np.sort(np.array(v)); m = len(v)
    star = float(np.max(np.abs(v - (np.arange(m) + 0.5) / m))) + 0.5/m
    out[str(k)] = dict(n=m, star=star)
    print("mode", k, "non-frozen", m, "star discrepancy of sqrt(M_v) mod 1:", round(star, 5), " 1/sqrt(m) =", round(1/math.sqrt(m), 5))
json.dump(out, open("mform.json", "w"), indent=1)
