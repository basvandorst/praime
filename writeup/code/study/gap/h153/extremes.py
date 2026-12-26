# gapH153: extremes of model R over many Y: random Y in a long window, and consecutive Y. Registered P1-P4.
import sys, math, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); mode = sys.argv[2]; nY = int(sys.argv[3]); H = float(sys.argv[4]) if len(sys.argv) > 4 else 2000.0
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
Gt = F - kap[:, None] * M; Gt = Gt - Gt.mean(1, keepdims=True)
T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0); TL = T * ell
if mode == "random":
    rng = np.random.default_rng(153); HY = int(2 * math.sqrt(Y0) * H); Ys = np.sort(Y0 + rng.integers(0, HY, nY))
else:
    Ys = Y0 + np.arange(nY)
R = np.zeros(nY)
for it, Y in enumerate(Ys):
    phi, lam = phases(int(Y), Nn); R[it] = interp_rows(Gt, phi).sum()
x = R / TL; sd = x.std(ddof=1); m = x.mean()
k4 = ((x - m) ** 4).mean() / x.var() ** 2; k6 = ((x - m) ** 6).mean() / x.var() ** 3
n = nY
def gmax(sd, n):
    L = math.sqrt(2 * math.log(2 * n)); return sd * (L - (math.log(math.log(2 * n)) + math.log(4 * math.pi)) / (2 * L))
# effective sample size from the autocorrelation (consecutive mode)
if mode == "consecutive":
    xc = x - m; ac = np.correlate(xc, xc, 'full')[nY - 1:] / (xc @ xc); tau = 1 + 2 * ac[1:np.argmax(ac < 0) if (ac < 0).any() else nY].sum(); neff = nY / max(tau, 1)
else:
    neff = nY
print(f"Y0={Y0:.0e} {mode} nY={nY} H={H:g}: sd R/(T ell)={sd:.3f} mean={m:.3f}; max|R|/(T ell)={np.abs(x).max():.3f} (max {x.max():.3f}, min {x.min():.3f}); kurtosis {k4:.3f}; M6/sd^6 {k6:.2f}; n_eff={neff:.0f}; Gaussian E max (sd 0.33, n_eff)={gmax(0.33, neff):.3f}, (measured sd)={gmax(sd, neff):.3f}; tail: P(|x|>2sd)={np.mean(np.abs(x-m)>2*sd):.4f} (Gauss 0.0455), P(|x|>3sd)={np.mean(np.abs(x-m)>3*sd):.5f} (Gauss 0.0027)")
json.dump(dict(Y0=Y0, mode=mode, nY=nY, H=H, sd=sd, mean=m, max=float(x.max()), min=float(x.min()), kurt=k4, m6=k6, neff=neff, Ys=[int(Ys[0]), int(Ys[-1])]), open(f"ext_{Y0}_{mode}_{nY}.json", "w"))
