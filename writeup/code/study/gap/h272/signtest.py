"""P6: is the Delta sign bias a 10^k artefact? 10^k vs size-matched random Y."""
import sys, os, math, random, json
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from bulk import piece, split
from sympy import divisor_count

def batch(Y, npieces, seed):
    rnd = random.Random(seed); A = math.isqrt(Y); d = []
    for _ in range(npieces):
        x0 = rnd.randrange(A, 2*A); l, D, r = piece(Y, x0)
        for m in (1, 2, 4):
            M = max(2, round(m*math.sqrt(l)))
            sm, sp = split(r, D, M); nS = len(set(sm)|set(sp))
            if nS >= 10: d.append(len(sp) - len(sm))
    return d

out = {}
r0 = random.Random(2026)
for lab, Y in [('1e8', 10**8), ('rand1e8', r0.randrange(10**8, 2*10**8)),
               ('1e9', 10**9), ('rand1e9', r0.randrange(10**9, 2*10**9))]:
    d = batch(Y, 120, 99)
    pos = sum(1 for x in d if x > 0); n = len(d)
    sd = 0.5/math.sqrt(n)
    out[lab] = dict(Y=Y, n=n, frac_pos=pos/n, sigma=(pos/n - 0.5)/sd,
                    dY=int(divisor_count(Y)), mean_delta=float(np.mean(d)))
    print(f"{lab:9s} Y={Y:<12d} d(Y)={out[lab]['dY']:<4d} n={n:<4d} "
          f"frac(Delta>0)={pos/n:.4f}  {out[lab]['sigma']:+.2f} sigma  "
          f"mean Delta={np.mean(d):+.3f}")
json.dump(out, open('signtest.json','w'))
