#!/usr/bin/env python3
"""Null: random sieve (random class a_p per odd prime p <= z, constant weight 1 on odd survivors),
nested windows [1, 2^j], same W-conditioned pipeline, truncated singular series S_z(h) for p > 11 up to z.
For each realisation: e_j for j = j0..j1 and the rms of a linear fit in j (in % of mean).
Also the scatter of e_j1 across realisations (single-window sd), and the corr of e between adjacent j."""
import numpy as np, sys, math
from sympy import primerange

W = 2310
j0, j1, z, nreal = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
odd_p = list(primerange(3, z + 1))
rng = np.random.default_rng(int(sys.argv[5]) if len(sys.argv) > 5 else 0)

def tail(hs):
    logS = np.zeros(len(hs))
    for p in odd_p:
        if p <= 11:
            continue
        div = (hs % p == 0)
        logS += np.where(div, math.log((1 - 1 / p) / (1 - 1 / p) ** 2), math.log((1 - 2 / p) / (1 - 1 / p) ** 2))
    return np.exp(logS)

tails = {}
for j in range(j0, j1 + 1):
    x = 1 << j; H = x // 2; hs = np.arange(1, H + 1); tails[j] = (hs, tail(hs))

def pipeline(f, x, hs, S):
    H = hs[-1]; L = 1
    while L < 2 * x: L <<= 1
    F = np.fft.rfft(f, L); R = np.fft.irfft(F * np.conj(F), L)[:H + 1]
    n = np.arange(1, x + 1)
    Na = np.bincount(n % W, weights=f, minlength=W)
    FN = np.fft.fft(Na); Cw = np.real(np.fft.ifft(FN * np.conj(FN)))
    main = Cw[hs % W] * (W / x) * (1 - hs / x) * S
    E = R[hs] - main
    D = float(np.sum(R[hs]))  # weights 0/1: Lambda^2 = Lambda
    return float(np.sum(E ** 2)) / D

rms_list = []; rms2_list = []; last = []; allE = []
xmax = 1 << j1
n = np.arange(1, xmax + 1)
for r in range(nreal):
    s = (n & 1).astype(bool)
    for p in odd_p:
        a = rng.integers(0, p)
        s &= (n % p != a)
    f = s.astype(np.float64)
    es = []
    for j in range(j0, j1 + 1):
        hs, S = tails[j]
        es.append(pipeline(f[:1 << j], 1 << j, hs, S))
    es = np.array(es); js = np.arange(j0, j1 + 1)
    c = np.polyfit(js, es, 1); res = es - np.polyval(c, js)
    c2 = np.polyfit(js, es, 2); res2 = es - np.polyval(c2, js)
    rms_list.append(100 * res.std(ddof=2) / es.mean()); rms2_list.append(100 * res2.std(ddof=3) / es.mean()); last.append(es[-1]); allE.append(es)
allE = np.array(allE)
print(f"null random sieve z={z}, nested [1,2^j] j={j0}..{j1}, {nreal} realisations")
print(f"mean e per j: " + ' '.join(f'{v:.4f}' for v in allE.mean(0)))
print(f"single-window sd across realisations per j (% of mean): " + ' '.join(f'{100*allE[:,i].std(ddof=1)/allE[:,i].mean():.1f}' for i in range(allE.shape[1])))
print(f"corr of e between adjacent j (nested, 50% overlap): " + ' '.join(f'{np.corrcoef(allE[:,i],allE[:,i+1])[0,1]:.2f}' for i in range(allE.shape[1]-1)))
rms_list = np.array(rms_list)
print(f"rms of linear fit in j per realisation: median {np.median(rms_list):.2f} %, 10th pct {np.percentile(rms_list,10):.2f} %, min {rms_list.min():.2f} %, mean {rms_list.mean():.2f} %")
rms2_list=np.array(rms2_list)
print(f"rms of quadratic fit: median {np.median(rms2_list):.2f} %, 10th pct {np.percentile(rms2_list,10):.2f} %, min {rms2_list.min():.2f} %")
np.save(f"nullnest_{j0}_{j1}_{z}.npy", allE)
