import sys, math, numpy as np
Y0 = int(float(sys.argv[1])); H = float(sys.argv[2]); NPHI = 50
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Nn, F, M, kap = (d[k] for k in ("Nn","F","M","kap"))
G = F - kap[:, None] * M; G = G - G.mean(1, keepdims=True)
un, inv = np.unique(Nn, return_inverse=True); Sn = np.zeros((len(un), NPHI)); np.add.at(Sn, inv, G)
amp = np.sqrt((Sn ** 2).mean(1)); sq = np.sqrt(un.astype(float)); tot = amp.sum() ** 2 - (amp ** 2).sum()
cs = (0.5, 1, 2, 5, 10); acc = np.zeros(len(cs))
for i0 in range(0, len(un), 400):
    sl = slice(i0, i0 + 400)
    sw = 2 * H * np.abs(sq[sl, None] - sq[None, :]); W = amp[sl, None] * amp[None, :]
    for r in range(sw.shape[0]): sw[r, i0 + r] = np.inf
    for k, c in enumerate(cs): acc[k] += W[sw < c].sum()
print(f"Y0={Y0:.0e} H={H:g}: " + "; ".join(f"frac weight sweep<{c}: {a/tot:.5f}" for c, a in zip(cs, acc)))
T = Y0 ** (1/6); s = un <= 0.4 * T * T; sqs = sq[s]; sw = 2 * H * np.abs(sqs[:, None] - sqs[None, :]); np.fill_diagonal(sw, np.inf)
print(f"  n <= 0.4 T^2 = {0.4*T*T:.0f}: {s.sum()} n; min relative sweep {sw.min():.2f} cycles; H/sqrt(s_max)={H/math.sqrt(un[s].max()):.2f}; fraction of those pairs below 2 cycles {np.mean(sw<2):.4f}")
