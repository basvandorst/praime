"""I = int_0^inf lambda^(-1/3) P_edge(lambda) dlambda with the exact-in-s evaluator.
phi: Gauss-Legendre per piece between breakpoints phi = lam/8 - m (m1 jumps) and phi = lam/2 - m (W_{m1} = 2).
lambda: [0,2] exact; pieces [2, 8/3], [8/3, 8], [8m, 8m+8] for 8m < Lmax; GL in lambda on each piece.
usage: integrate.py nphi nlam Lmax
"""
import numpy as np, sys, json, time
from numpy.polynomial.legendre import leggauss
from exact_s import pedge_phi

def pedge(lam, nphi):
    bps = {0.0, 1.0}
    for m in range(0, int(lam / 8) + 2):
        for c in (lam / 8 - m, lam / 2 - m):
            if 0 < c < 1: bps.add(c)
    bps = sorted(bps)
    x, w = leggauss(nphi)
    tot = 0.0
    for a, b in zip(bps[:-1], bps[1:]):
        if a == 0.0:
            # W_0 ~ sqrt(phi): substitute phi = b u^2, dphi = 2 b u du, u in [0, 1]
            u = x / 2 + 0.5; wu = w / 2
            ph = b * u ** 2; ww = wu * 2 * b * u
        else:
            ph = (b - a) / 2 * x + (a + b) / 2; ww = (b - a) / 2 * w
        for p, wt in zip(ph, ww):
            tot += wt * pedge_phi(lam, p)
    return tot

if __name__ == "__main__":
    nphi = int(sys.argv[1]); nlam = int(sys.argv[2]); Lmax = float(sys.argv[3])
    t0 = time.time()
    I0 = 1.5 * 2 ** (2 / 3) - 0.15 * 2 ** (5 / 3)
    pieces = [(2.0, 8 / 3), (8 / 3, 8.0)]
    a = 8.0
    while a < Lmax:
        pieces.append((a, min(a + 8, Lmax))); a += 8
    x, w = leggauss(nlam)
    I = I0; parts = []
    for a, b in pieces:
        ll = (b - a) / 2 * x + (a + b) / 2; ww = (b - a) / 2 * w
        part = sum(wt * lam ** (-1 / 3) * pedge(lam, nphi) for lam, wt in zip(ll, ww))
        parts.append((a, b, part)); I += part
    print(json.dumps(dict(nphi=nphi, nlam=nlam, Lmax=Lmax, I0=I0, I_upto_Lmax=I, seconds=time.time() - t0)))
    json.dump(dict(nphi=nphi, nlam=nlam, Lmax=Lmax, I0=I0, I_upto_Lmax=I, parts=parts), open(f"I_nphi{nphi}_nlam{nlam}_L{int(Lmax)}.json", "w"), indent=1)
