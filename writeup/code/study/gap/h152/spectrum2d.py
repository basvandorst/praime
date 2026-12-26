#!/usr/bin/env python3
"""h152: 2-d Fourier spectrum of Phi(alpha, beta') = 1[1 - alpha <= m(beta')] at R = 10, 30, 100 on a 2048 x 2048 grid.
Reports the share of the non-constant mass on the line r' = 0 (marginal part), on |r'| <= 5, and the cumulative
share in |r| <= 1/rho, 2/rho, 4/rho; checks Phi^(r, 0) against (e(r m) - 1)/(2 pi i r) averaged over beta'."""
import json, math, sys
import numpy as np
N = 2048
res = {}
for R in (10.0, 30.0, 100.0):
    gamma = 4 / R ** 2; W = int(1.5 * R + 3)
    b = (np.arange(N) + 0.5) / N
    m = np.full(N, np.inf)
    for k in range(1, W + 1):
        kb = k * b; m = np.minimum(m, k * k * gamma + np.abs(kb - np.rint(kb)))
    a = (np.arange(N) + 0.5) / N          # alpha
    t = 1 - a                             # t = 1 - alpha
    Phi = (t[:, None] <= m[None, :]).astype(float)   # rows alpha (r), cols beta' (r')
    rho = Phi.mean()
    F = np.fft.fft2(Phi) / (N * N)
    P = np.abs(F) ** 2; P[0, 0] = 0.0
    tot = P.sum()                          # = Var Phi
    r = np.fft.fftfreq(N) * N; rp = r.copy()
    line0 = P[:, 0].sum() / tot
    rp_abs = np.abs(rp)
    small_rp = P[:, rp_abs <= 5].sum() / tot
    r_abs = np.abs(r)
    cum = {}
    for c in (0.5, 1, 2, 4, 8):
        cum[str(c)] = float(P[r_abs <= c / rho, :].sum() / tot)
    cum_rp = {}
    for c in (1, 3, 10, 30, 100):
        cum_rp[str(c)] = float(P[:, rp_abs <= c].sum() / tot)
    # check of the formula for the r' = 0 line
    chk = []
    for rr in (1, 2, 5, 10, 20):
        exact = np.mean((np.exp(2j * np.pi * rr * m) - 1) / (2j * np.pi * rr))
        # our FFT convention: F[r] = mean Phi e(-r alpha); formula derived for e(-r alpha): coefficient (e(rm)-1)/(2 pi i r)
        chk.append(dict(r=rr, fft=[float(F[rr, 0].real), float(F[rr, 0].imag)], formula=[float(exact.real), float(exact.imag)]))
    res[str(R)] = dict(R=R, gamma=gamma, rho=float(rho), varPhi=float(tot), marginal_share_line_r0=float(line0),
                       share_abs_rp_le5=float(small_rp), cum_share_r_le_c_over_rho=cum, cum_share_rp_le_c=cum_rp,
                       sorted_rp_mass_top10=[[int(rp[i]), float(P[:, i].sum() / tot)] for i in np.argsort(-P.sum(axis=0))[:10]],
                       check_r0_line=chk)
    print("R=%g rho=%.4f VarPhi=%.4f  line r'=0 share=%.3f  |r'|<=5 share=%.3f  cum |r|<=c/rho: %s  cum |r'|<=c: %s" %
          (R, rho, tot, line0, small_rp, cum, cum_rp))
    print("   top r' rows:", res[str(R)]['sorted_rp_mass_top10'][:6])
    print("   check r'=0 line:", [(c['r'], round(c['fft'][0], 5), round(c['formula'][0], 5), round(c['fft'][1], 5), round(c['formula'][1], 5)) for c in chk])
json.dump(res, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH152/spectrum2d.json', 'w'), indent=1)
