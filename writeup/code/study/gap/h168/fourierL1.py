# gapH168 (loop 1050): truncated Fourier L1 norms of Phi(alpha, beta'; gamma) on a 2048^2 grid, R = 10, 30, 100 (gamma = 4/R^2).
import json, math, numpy as np
N = 2048; res = {}
for R in (10.0, 30.0, 100.0):
    gamma = 4 / R ** 2; W = int(1.5 * R + 3)
    b = (np.arange(N) + 0.5) / N; m = np.full(N, np.inf)
    for k in range(1, W + 1):
        kb = k * b; m = np.minimum(m, k * k * gamma + np.abs(kb - np.rint(kb)))
    a = (np.arange(N) + 0.5) / N; t = 1 - a
    Phi = (t[:, None] <= m[None, :]).astype(float); rho = Phi.mean()
    F = np.abs(np.fft.fft2(Phi) / (N * N)); F[0, 0] = 0.0
    r = np.abs(np.fft.fftfreq(N) * N)
    rows = []
    for Nc in (8, 16, 32, 64, 128, 256, 512, 1000):
        mr = r <= Nc
        S0 = float(F[mr, 0].sum()); S1 = float(F[np.ix_(mr, mr)].sum() - S0)
        rows.append(dict(N=Nc, S0=S0, S1=S1))
        print(f"R={R:g} rho={rho:.4f} N={Nc:4d} S0={S0:.4f} S1={S1:.4f} S1/S0={S1/S0:.2f}")
    def slope(key, lo, hi, logx):
        d = {q['N']: q[key] for q in rows}
        if logx: return (d[hi] - d[lo]) / math.log(hi / lo)
        return math.log(d[hi] / d[lo]) / math.log(hi / lo)
    s0 = slope('S0', 128, 512, True); a1 = slope('S1', 64, 512, False)
    print(f"   S0 slope vs ln N (128..512) = {s0:.3f} (1/pi = {1/math.pi:.3f});  S1 exponent (64..512) = {a1:.3f}")
    res[str(R)] = dict(R=R, gamma=gamma, rho=float(rho), rows=rows, S0_slope_lnN=s0, S1_exponent=a1)
json.dump(res, open("fourierL1.json", "w"), indent=1)
