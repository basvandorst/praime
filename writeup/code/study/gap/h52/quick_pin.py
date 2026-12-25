# quick check of the pinned derivation against actual phases on a small shell at R = 20000, H = 6000
import numpy as np, math, json
import deficit_model as dm
R, H = 20000, 6000
D = dm.directions(40); q, p, n, N = D.T; t = np.sqrt(n.astype(float)); s = N / n
rs = np.arange(R, R + H); w = rs ** (-2/3); rwin = np.linspace(R, R + H - 1, dm.NC_WIN); wwin = rwin ** (-2/3)
tot_a = tot_d = 0.0; cnt = 0; worst = []
for i in range(len(n)):
    if abs(t[i] - round(t[i])) < 1e-9: continue
    rr = dm.resonances(int(n[i]), int(N[i]))
    ks = [(a, b) for a, b, j, sg in rr]
    if not any(a*d - b*c for (a, b) in ks for (c, d) in ks): continue
    rr_s = sorted(rr, key=lambda z: (abs(z[0]) + z[1], z[2])); first = rr_s[0]
    second = next(z for z in rr_s[1:] if first[0]*z[1] - first[1]*z[0] != 0)
    lams = t[i]**3 / rwin
    pd = dm.P_pinned_win(lams, s[i], (first, second), int(n[i]), rwin, wwin)
    pa = (dm.E_actual(rs, int(n[i]), int(N[i]), s[i]) * w).mean()
    tot_a += pa; tot_d += pd; cnt += 1; worst.append((abs(pa - pd), int(q[i]), int(p[i]), first, second, pa, pd))
print("pinned dirs", cnt, "actual sum %.4f derived sum %.4f" % (tot_a, tot_d))
for x in sorted(worst, reverse=True)[:5]: print(x)
