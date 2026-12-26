# gapH151: window decorrelation audit. Relative sweep of two n-phases over the window: Delta(2 sqrt(n(Y+1))) over Y in [Y0, Y0+2 sqrt(Y0) H]
# is 2H sqrt(n) (1+o(1)); two n's decorrelate when 2H|sqrt n - sqrt n'| >> 1. Weight pairs by |amplitude| of S_n (rms over phi).
import sys, math, numpy as np
Y0 = int(float(sys.argv[1])); H = float(sys.argv[2]); NPHI = 50
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Nn, F, M, kap = (d[k] for k in ("Nn","F","M","kap"))
G = F - kap[:, None] * M; G = G - G.mean(1, keepdims=True)
un, inv = np.unique(Nn, return_inverse=True); Sn = np.zeros((len(un), NPHI)); np.add.at(Sn, inv, G)
amp = np.sqrt((Sn ** 2).mean(1)); tot = amp.sum() ** 2 - (amp ** 2).sum()
sq = np.sqrt(un.astype(float))
sweep = 2 * H * np.abs(sq[:, None] - sq[None, :])
# exact sweep check at the window ends
Y1 = Y0 + 2 * math.sqrt(Y0) * H
exact = 2 * (np.sqrt(un * (Y1 + 1.0)) - np.sqrt(un * (Y0 + 1.0)))
print(f"Y0={Y0:.0e} H={H:g}: sweep of a single phase over the window: 2H sqrt(n): n=1 {2*H:.1f} cycles, exact {exact[0]:.1f}; n_max {2*H*sq[-1]:.0f}, exact {exact[-1]:.0f}")
W = amp[:, None] * amp[None, :]; np.fill_diagonal(W, 0)
for c in (0.5, 1, 2, 5, 10):
    print(f"  weight fraction of pairs n!=n' with relative sweep < {c} cycles: {W[sweep < c].sum()/tot:.4f}")
# minimum relative sweep among pairs with both n <= 0.4 T^2
T = Y0 ** (1/6); s = un <= 0.4 * T * T
sw = sweep[np.ix_(s, s)]; np.fill_diagonal(sw, np.inf)
print(f"  n <= 0.4 T^2 = {0.4*T*T:.0f}: {s.sum()} values of n; min relative sweep {sw.min():.2f} cycles; note's bound H/sqrt(s_max) = {H/math.sqrt(un[s].max()):.2f}")
