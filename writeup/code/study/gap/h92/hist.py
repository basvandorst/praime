import math, json, sys
from math import gcd, isqrt
import numpy as np
def run(TLO, THI):
    w01 = []; s10 = []
    for q in range(1, THI + 1):
        for p in range(1, THI + 1):
            n = p*p + q*q
            if n < TLO*TLO or n > THI*THI or gcd(p, q) != 1: continue
            N = (q * pow(p, -1, n)) % n
            w = (N*N + 1)//n
            if isqrt(w)**2 != w: w01.append(math.sqrt(w) % 1.0)
            if isqrt(n)**2 != n: s10.append(math.sqrt(n) % 1.0)
    res = {}
    for name, v in (("(0,1)", w01), ("(1,0)", s10)):
        v = np.sort(np.array(v)); m = len(v)
        star = float(np.max(np.abs(v - (np.arange(m) + 0.5)/m))) + 0.5/m
        h, _ = np.histogram(v, bins=10, range=(0, 1))
        res[name] = dict(m=m, star=round(star, 5), hist_rel=[round(x*10/m, 3) for x in h])
    return res
out = {}
for TLO, THI in ((50, 100), (100, 200), (200, 400)):
    r = run(TLO, THI); out["%d-%d" % (TLO, THI)] = r
    print(TLO, THI, r)
json.dump(out, open("hist.json", "w"), indent=1)
