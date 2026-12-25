"""Facet samples (h58 sampler, unchanged) with, per facet: J, rho_J, ell_1, the coset-J points in D_J,
the realised ring width w_real = rho_J - min_i |P_i| (the proof: all three points lie within w of the circle |x| = rho_J),
the minimal torsion order k <= 10 with its reduced |k g mod L|, and the proof's predicted width
w_pred(k) = (rho_J - rho_{J-k}) + |g_k| minimised over k <= min(10, J/2).
usage: facets_ring.py mu N_log2 seed reps out.json"""
import numpy as np, sys, json, time
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h58')
import qmc as Q
from scipy.stats import qmc
mu = float(sys.argv[1]); L = int(sys.argv[2]); seed0 = int(sys.argv[3]); REPS = int(sys.argv[4]); outf = sys.argv[5]
N1 = 2 ** L; t = time.time(); rows = []
for rep in range(REPS):
    seed = seed0 + rep
    sob = qmc.Sobol(d=7, scramble=True, seed=seed); U = sob.random(N1); N = N1
    x, y = Q.haar_from_uniform(U[:, 0], U[:, 1])
    t0, t1, g0, g1, phi = U[:, 2], U[:, 3], U[:, 4], U[:, 5], U[:, 6]
    facet = np.zeros(N, bool); jf = np.full(N, -1, np.int64)
    fast = y < Q.YMAX
    bands = [(0.86, 2.0), (2.0, 4.0), (4.0, 8.0), (8.0, 16.0), (16.0, 32.0), (32.0, Q.YMAX)]
    for (ylo, yhi) in bands:
        sel = np.where(fast & (y >= ylo) & (y < yhi))[0]
        active = sel.copy(); j = 0
        while len(active) > 0:
            R = np.sqrt(2 * (j + phi[active]) * mu)
            f0 = np.mod(t0[active] + j * g0[active], 1.0); f1 = np.mod(t1[active] + j * g1[active], 1.0)
            K2 = int(np.ceil(R.max() / np.sqrt(ylo))) + 1; K1 = int(np.ceil(R.max() * np.sqrt(yhi))) + 1
            per = (2 * K1 + 1) * (2 * K2 + 1); cs = max(1, int(6e6 // per))
            hit = np.zeros(len(active), bool); nc = np.zeros(len(active), bool)
            for s in range(0, len(active), cs):
                sl = slice(s, s + cs)
                cc, nn = Q.facet_vec(x[active[sl]], y[active[sl]], f0[sl], f1[sl], R[sl], ylo, yhi)
                hit[sl] = cc > 0; nc[sl] = nn
            facet[active[hit]] = nc[hit]; jf[active[hit]] = j
            active = active[~hit]; j += 1
    for i in np.where(facet & fast)[0]:
        xi_, yi = x[i], y[i]; sy = np.sqrt(yi); J = int(jf[i])
        b1 = np.array([1 / sy, 0.0]); b2 = np.array([xi_ / sy, sy]); B = np.stack([b1, b2], 1)
        gvec = g0[i] * b1 + g1[i] * b2
        rhoJ = np.sqrt(2 * (J + phi[i]) * mu)
        # coset-J points in D_J
        f0 = (t0[i] + J * g0[i]) % 1.0; f1 = (t1[i] + J * g1[i]) % 1.0
        pts = []
        for n_ in range(int(np.floor(-f1 - rhoJ / sy)) - 1, int(np.ceil(-f1 + rhoJ / sy)) + 2):
            v = f1 + n_
            for m_ in range(int(np.floor(-f0 - v * xi_ - rhoJ * sy)) - 1, int(np.ceil(-f0 - v * xi_ + rhoJ * sy)) + 2):
                P = (f0 + m_) * b1 + v * b2
                if P @ P < rhoJ * rhoJ: pts.append(np.hypot(*P))
        pts = np.array(pts)
        w_real = float(rhoJ - pts.min()) if len(pts) else float('nan')
        # shortest vector
        best = None
        for a in range(-4, 5):
            for b in range(-4, 5):
                if a == 0 and b == 0: continue
                vv = a * b1 + b * b2; n = vv @ vv
                if best is None or n < best[0]: best = (n, vv)
        l1 = float(np.sqrt(best[0]))
        gk = []
        for k in range(1, 11):
            c = np.linalg.solve(B, k * gvec); c -= np.round(c); red = B @ c
            m = min(np.hypot(*(red + a * b1 + b * b2)) for a in range(-2, 3) for b in range(-2, 3))
            gk.append(float(m))
        wp = []
        for k in range(1, 11):
            if k <= J / 2:
                rk = np.sqrt(max(rhoJ ** 2 - 2 * k * mu, 0.0))
                wp.append((float(rhoJ - rk + gk[k - 1]), k))
        wpred, kbest = min(wp) if wp else (float('nan'), 0)
        rows.append(dict(J=J, rhoJ=float(rhoJ), l1=l1, npts=int(len(pts)), w_real=w_real, gk=gk, k_best=kbest, w_pred=wpred))
    print(f"rep {rep}: facets so far {len(rows)}, t={time.time()-t:.0f}s", flush=True)
Ntot = N1 * REPS
wr = np.array([r['w_real'] for r in rows]); wpd = np.array([r['w_pred'] for r in rows]); rj = np.array([r['rhoJ'] for r in rows])
out = dict(mu=mu, N=Ntot, n_facet=len(rows), P=len(rows) / Ntot,
           w_real_over_mu=dict(med=float(np.median(wr / mu)), q90=float(np.quantile(wr / mu, 0.9)), max=float((wr / mu).max())),
           w_pred_over_mu=dict(med=float(np.median(wpd / mu)), q90=float(np.quantile(wpd / mu, 0.9)), max=float((wpd / mu).max())),
           frac_w_real_le_w_pred=float(np.mean(wr <= wpd + 1e-12)),
           k_best_hist={str(k): int(np.sum([r['k_best'] == k for r in rows])) for k in range(0, 11)},
           g_kbest_over_mu_med=float(np.median([r['gk'][r['k_best'] - 1] / mu for r in rows if r['k_best'] > 0])),
           thin_share=float(np.mean(rj > 1.0)), rhoJ_max=float(rj.max()),
           rows=rows[:300], t=time.time() - t)
json.dump(out, open(outf, 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'rows'}))
