# Data-side decomposition of V_1 - V_3 (sharp cell [450000,600000), p = 1 mod 4) into own-conductor-k, own-conductor-4k and cross-L parts.
# S1 = (A1 + A2)/2 with A1 = sum_all p (k*/p) [conductor k], A2 = sum_all p (k*/p) chi_-4(p) [conductor 4k].
# S1^2 - P1 = (1/4)[(A1^2 - Pall) + (A2^2 - Pall) + 2 (A1 A2 - (P1 - P3))]. Prime-group bootstrap (16 groups) with resample baselines.
import numpy as np, json
d = np.load('colsums_all.npz'); ks = d['ks']; S1 = d['S1'].astype(float); S3 = d['S3'].astype(float); primes = d['primes']; grp = d['grp']; cls = d['cls']; xc = float(d['xc'])
G, K = S1.shape; r = ks / xc
# per-group counts of coprime primes by class
N1g = np.bincount(grp[cls == 1], minlength=G).astype(float); N3g = np.bincount(grp[cls == 0], minlength=G).astype(float)
P1g = np.tile(N1g[:, None], (1, K)); P3g = np.tile(N3g[:, None], (1, K))
for i, p in enumerate(primes):
    m = (ks % int(p) == 0)
    if m.any():
        if cls[i]: P1g[grp[i], m] -= 1
        else: P3g[grp[i], m] -= 1
A1 = S1 + S3; A2 = S1 - S3
rng = np.random.default_rng(7); B = 300
W = np.vstack([np.ones((1, G)), rng.multinomial(G, np.ones(G) / G, size=B).astype(float)])
bands = [(0.31, 0.36), (0.6, 0.72), (0.9, 1.1), (1.2, 2.0), (4.0, 5.5)]
def comps(w, m):
    a1 = w @ A1[:, m]; a2 = w @ A2[:, m]; s1 = w @ S1[:, m]
    p1 = w @ P1g[:, m]; p3 = w @ P3g[:, m]; b1 = (w ** 2) @ P1g[:, m]; b3 = (w ** 2) @ P3g[:, m]   # resample baselines
    own1 = (a1 ** 2 - (b1 + b3)) / (4 * p1); own2 = (a2 ** 2 - (b1 + b3)) / (4 * p1); cross = 2 * (a1 * a2 - (b1 - b3)) / (4 * p1)
    tot = (s1 ** 2 - b1) / p1
    return np.array([tot.mean(), own1.mean(), own2.mean(), cross.mean()])
res = {}
print('band | class | V (check 9ww) | own cond k | own cond 4k | cross-L   (bootstrap s.e.)')
for lo, hi in bands:
    m0 = (r >= lo) & (r < hi); out = {}
    for c in (1, 3):
        m = m0 & (ks % 4 == c)
        vals = np.array([comps(W[b], m) for b in range(B + 1)])
        out[c] = vals
        print('[%.2f,%.2f) cls %d n=%d : V %+.4f (%.4f) | %+.4f (%.4f) | %+.4f (%.4f) | %+.4f (%.4f)' % ((lo, hi, c, m.sum()) + tuple(x for j in range(4) for x in (vals[0, j], vals[1:, j].std()))))
    D = out[1] - out[3]
    print('   diff 1-3 :        %+.4f (%.4f) | %+.4f (%.4f) | %+.4f (%.4f) | %+.4f (%.4f)' % tuple(x for j in range(4) for x in (D[0, j], D[1:, j].std())))
    res['%g-%g' % (lo, hi)] = dict(V1=out[1][0].tolist(), V3=out[3][0].tolist(), D=D[0].tolist(), Dse=D[1:].std(0).tolist(), V1se=out[1][1:].std(0).tolist(), V3se=out[3][1:].std(0).tolist())
json.dump(res, open('analyze_all.json', 'w'), indent=1)
