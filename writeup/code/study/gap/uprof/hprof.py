import numpy as np, json, sys
out = {}
M = 1 << 22
b = (np.arange(M, dtype=np.float64) + 0.5) / M
hs = [1, 2, 3, 5, 8, 12, 20, 30, 50, 80, 120, 200, 300, 500, 800, 1200]
for gamma in [1e-4, 1e-6]:
    K0 = 1.1447 * gamma ** (-1 / 3)
    W = int(3 * K0) + 1
    a = np.full(M, np.inf)
    for k in range(1, W + 1):
        kb = k * b
        a = np.minimum(a, k * k * gamma + np.abs(kb - np.rint(kb)))
    a = 1.0 - a
    res = {'K0': K0}
    rows = []
    for h in hs:
        F = np.abs(np.fft.fft(np.exp(-2j * np.pi * h * a))) / M
        Rmax = 1 << 21
        u = F[:Rmax] / (2 * np.pi * h)      # one-sided R >= 0; R<0 by symmetry (real a -> |F(-R)| = |F(R)| for e(-ha)? not exactly; compute both)
        um = F[M - Rmax:][::-1] / (2 * np.pi * h)  # R = -1 .. -Rmax
        tot = float(u.sum() + um[:-1].sum())
        l2 = float((u ** 2).sum() + (um[:-1] ** 2).sum())
        Np = int(1.5 * K0 * 578)
        box = float(u[:Np + 1].sum() + um[:Np].sum())
        rows.append({'h': h, 'L1_all': tot, 'L1_box_Nprime': box, 'L2': l2, 'u0': float(u[0])})
        print(gamma, h, round(tot, 4), round(box, 4), round(l2, 6), round(float(u[0]), 5)); sys.stdout.flush()
    res['rows'] = rows
    # interpolate L1(h) in log-log and sum h <= N for N = 578 (eps=0.25 at gamma=1e-6) and N = 1.27 K0/eps generally
    H = np.array([r['h'] for r in rows], float); L = np.array([r['L1_all'] for r in rows])
    for eps in [0.25, 0.1]:
        N = 1.45 / (eps * gamma ** (1 / 3))
        hh = np.arange(1, int(N) + 1, dtype=float)
        Lh = np.exp(np.interp(np.log(hh), np.log(H), np.log(L)))
        res['sum_L1_h<=N_eps%g' % eps] = float(Lh.sum())
        res['N_eps%g' % eps] = N
        res['ratio_to_K0_eps%g' % eps] = float(Lh.sum() / K0)
    out['gamma=%g' % gamma] = res
    print({k: v for k, v in res.items() if k != 'rows'})
json.dump(out, open('hprof.json', 'w'), indent=1)
