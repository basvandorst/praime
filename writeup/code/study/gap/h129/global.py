"""gapH129: global band hull for consecutive Y at 1e9; vertex counts per x-octave."""
import math, json, numpy as np
Y0 = 10 ** 9; NY = 4000
z = 1000; A = math.isqrt(Y0)
xs = np.arange(z + 1, A + 1, dtype=np.int64); xl = xs.tolist()
edges = [1000, 2000, 4000, 8000, 16000, 31623]
def hull_counts(Y):
    ys = (Y // xs + 1).tolist()
    H = []
    for px, py in zip(xl, ys):
        while len(H) >= 2:
            (x1, y1), (x2, y2) = H[-2], H[-1]
            if (x2 - x1) * (py - y1) - (y2 - y1) * (px - x1) <= 0: H.pop()
            else: break
        H.append((px, py))
    c = [0] * 5
    for px, _ in H:
        for i in range(5):
            if px < edges[i + 1]: c[i] += 1; break
    return c
C = np.array([hull_counts(Y0 + i) for i in range(NY)], float)
json.dump(dict(Y0=Y0, NY=NY, edges=edges, C=C.tolist()), open('global_counts.json', 'w'))
V = C.sum(1); d = V - V.mean()
F = np.abs(np.fft.rfft(d)) ** 2; fr = np.fft.rfftfreq(NY); per = np.where(fr > 0, 1 / np.maximum(fr, 1e-12), np.inf)
m = (per >= 1000) & (per <= 4000) & (fr > 0)
print('V mean', V.mean(), 'sd', d.std(), 'band1000-4000 share', F[m].sum() / F[1:].sum())
# octave contributions to the 1000-4000 band of V: cross-spectrum decomposition  sum_i Re(F_i conj F_V)
FV = np.fft.rfft(d)
for i in range(5):
    Fi = np.fft.rfft(C[:, i] - C[:, i].mean())
    share = (Fi[m] * np.conj(FV[m])).real.sum() / (np.abs(FV[m]) ** 2).sum()
    own = (np.abs(Fi[m]) ** 2).sum() / (np.abs(Fi[1:]) ** 2).sum()
    top = np.argsort(np.abs(Fi[1:]) ** 2)[::-1][:4] + 1
    print('octave', edges[i], edges[i + 1], 'sd', C[:, i].std().round(2), 'share of V band power', round(share, 3), 'own band share', round(own, 3), 'top periods', [round(per[t]) for t in top])
