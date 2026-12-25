"""gapH129 Task B: local vertex counts N_x(Y) over consecutive Y, their spectra.
usage: local.py x  (Y0 = 1e9, 4000 consecutive Y)
"""
import math, sys, json
import numpy as np

Y0 = 10 ** 9
x = int(sys.argv[1]); NY = int(sys.argv[2]) if len(sys.argv) > 2 else 4000; WM = int(sys.argv[3]) if len(sys.argv) > 3 else 8
R = int(3 * x ** 1.5 / math.sqrt(Y0)) + 2
W = max(WM * R, 60)
lo, hi = x - W, x + W
xs = np.arange(lo, hi + 1, dtype=np.int64)
inner_lo, inner_hi = x - (W - R), x + (W - R)

def count(Y):
    ys = Y // xs + 1
    H = []
    for px, py in zip(xs.tolist(), ys.tolist()):
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (py - y1) - (y2 - y1) * (px - x1) <= 0: H.pop()
            else: break
        H.append((px, py))
    return sum(1 for p in H if inner_lo <= p[0] <= inner_hi)

N = np.array([count(Y0 + i) for i in range(NY)], float)
d = N - N.mean()
F = np.abs(np.fft.rfft(d)) ** 2
freqs = np.fft.rfftfreq(NY)
per = np.where(freqs > 0, 1 / np.maximum(freqs, 1e-12), np.inf)
tot = F[1:].sum()
def band(a, b):
    m = (per >= a) & (per <= b) & (freqs > 0)
    return float(F[m].sum() / tot)
q_est = x / Y0 ** (1 / 3)
top = np.argsort(F[1:])[::-1][:8] + 1
res = dict(x=x, NY=NY, R=R, W=W, npts=int(2 * W + 1), mean=float(N.mean()), sd=float(d.std()),
           q_est=q_est, top_periods=[(float(per[i]), float(F[i] / tot)) for i in top],
           band_x=band(0.8 * x, 1.25 * x), band_depth=band(700, 3000), band_154=band(1000, 4000),
           band_x_half=band(0.4 * x, 0.6 * x), band_xq=band(0.7 * x / q_est, 1.4 * x / q_est), band_long=band(4000, 1e9), band_short=band(2, 700),
           lag1=float(np.corrcoef(d[:-1], d[1:])[0, 1]))
print(json.dumps(res))
json.dump(dict(res, N=N.tolist()), open(f'local_{x}.json', 'w'))
