"""P5: the error at FIXED M as a function of piece length ell, over the range
section 285 item 5 flagged (ell = 1e3 .. 4e5). Exact Psi, float64 harmonics.
Usage: fixedm.py out.json
"""
import json
from math import pi
import numpy as np

def icbrt(n):
    r = int(round(n ** (1/3)))
    while r**3 > n: r -= 1
    while (r+1)**3 <= n: r += 1
    return r
def isqrt(n):
    r = int(n**0.5)
    while r*r > n: r -= 1
    while (r+1)**2 <= n: r += 1
    return r

def err_at(Y, x0, Ms=(50, 200, 800)):
    ell = max(2, icbrt(x0**4 // Y)); D = x0**3; Ym = Y % D
    u = np.empty(ell)
    for t in range(ell):
        u[t] = ((Ym * (x0*x0 - x0*t + t*t)) % D) / D
    Psi = u.sum() - ell/2.0
    out = {}
    cap = max(Ms); acc = 0.0; tw = 2*np.pi*u
    for lo in range(1, cap+1, 128):
        hi = min(lo+128, cap+1)
        ms = np.arange(lo, hi)
        c = np.sin(ms[:, None]*tw[None, :]).sum(axis=1)
        part = -np.cumsum(c/(pi*ms)) + acc
        acc = part[-1]
        for M in Ms:
            if lo <= M < hi: out[M] = abs(float(part[M-lo]) - Psi)
    return ell, out

res = []
for Y, fracs in [(10**10, (0.98,)), (10**12, (0.35, 0.6, 0.98)),
                 (10**14, (0.35, 0.6, 0.98)), (10**16, (0.35, 0.6, 0.98))]:
    xm = isqrt(Y)
    for f in fracs:
        x0 = int(xm*f)
        ell, e = err_at(Y, x0)
        res.append(dict(Y=Y, x0=x0, ell=ell, err={str(k): v for k, v in e.items()}))
        print(Y, x0, "ell", ell, {k: round(v, 4) for k, v in e.items()}, flush=True)
json.dump(res, open('/tmp/claude-1000/s/132649991495/scratchpad/fm.json', 'w'))
