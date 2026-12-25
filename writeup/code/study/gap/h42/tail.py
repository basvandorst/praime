"""Tail of P_edge: values at large lambda, power-law fit, and where the mass sits in s."""
import numpy as np, json
from pedge_exact import pedge, pedge_given
from numpy.polynomial.legendre import leggauss
lams = [16, 32, 64, 128, 256, 512, 1024]
P = [pedge(l, 4096, 24) for l in lams]
for l, p in zip(lams, P):
    print(f"lambda={l:5d}  P_edge={p:.4e}  P*lambda^2={p*l*l:.4f}  P*lambda^3={p*l**3:.1f}")
sl = np.polyfit(np.log(lams[2:]), np.log(P[2:]), 1)[0]
print("fitted exponent (64..1024):", sl)
# where in s: distribution of P over s bins at lambda = 128 (average over phi by Gauss 24 on pieces)
lam = 128.0
s = (np.arange(16384) + 0.5) / 16384
bps = sorted(set([0.0, 1.0] + [lam / 8 - m for m in range(0, int(lam / 8) + 2) if 0 < lam / 8 - m < 1]))
x, w = leggauss(24); acc = np.zeros_like(s)
for a, b in zip(bps[:-1], bps[1:]):
    for xx, ww in zip(x, w):
        acc += (b - a) / 2 * ww * pedge_given(lam, (b - a) / 2 * xx + (a + b) / 2, s)
dist = np.minimum(s, 1 - s)
for cut in (1 / lam ** 2, 1 / lam, 4 / lam, 16 / lam, 0.1, 0.5):
    print(f"mass with ||s|| < {cut:.5f}: {acc[dist < cut].sum() / acc.sum():.4f}")
# also mass near 1/2, 1/3
for r in (0.5, 1 / 3, 0.25):
    print(f"mass within 4/lam of {r:.4f}: {acc[np.abs(dist - r) < 4 / lam].sum() / acc.sum():.4f}")
json.dump(dict(lams=lams, P=P, exponent=float(sl)), open("tail.json", "w"), indent=1)
