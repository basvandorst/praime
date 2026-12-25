"""Glue dichotomy numerics: run the h58 facet sampler, keep the facet samples, and for each compute
  k* = min{k <= 10 : |k g mod L| < 0.1}  (torsion type), the reduced |g|, J, and
  the perpendicular coordinate <xi, g> mod 1 for xi = the dual vector perpendicular to the shortest
  lattice vector (the line-family coordinate of the proof), and the parallel coordinate mod |u|.
usage: glue.py mu N_log2 seed out.json"""
import numpy as np, sys, json, time
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h58')
import qmc as Q
from scipy.stats import qmc
mu = float(sys.argv[1]); L = int(sys.argv[2]); seed0 = int(sys.argv[3]); outf = sys.argv[4]; REPS = int(sys.argv[5])
N1 = 2 ** L
t = time.time()
rows = []
for rep in range(REPS):
  seed = seed0 + rep
  sob = qmc.Sobol(d=7, scramble=True, seed=seed); U = sob.random(N1); N = N1
  x, y = Q.haar_from_uniform(U[:, 0], U[:, 1])
  t0, t1, g0, g1, phi = U[:, 2], U[:, 3], U[:, 4], U[:, 5], U[:, 6]
  # replicate run() but keep indices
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
  idx = np.where(facet & fast)[0]
  for i in idx:
      xi_, yi = x[i], y[i]; sy = np.sqrt(yi)
      b1 = np.array([1 / sy, 0.0]); b2 = np.array([xi_ / sy, sy])
      B = np.stack([b1, b2], 1)          # columns
      gvec = g0[i] * b1 + g1[i] * b2
      # shortest vector
      best = None
      for a in range(-3, 4):
          for b in range(-3, 4):
              if a == 0 and b == 0: continue
              v = a * b1 + b * b2; n = v @ v
              if best is None or n < best[0]: best = (n, v, a, b)
      uvec = best[1]; l1 = np.sqrt(best[0])
      e_par = uvec / l1; e_perp = np.array([-e_par[1], e_par[0]])
      # dual vector xi perpendicular to u: xi = e_perp * l1 (|xi| = l1 for unimodular L)
      xi = e_perp * l1
      ks = []
      for k in range(1, 11):
          kg = k * gvec
          # reduce mod L
          c = np.linalg.solve(B, kg); c -= np.round(c)
          red = B @ c
          # refine over neighbours
          m = np.inf
          for a in range(-2, 3):
              for b in range(-2, 3):
                  w = red + a * b1 + b * b2; m = min(m, np.hypot(*w))
          ks.append(m)
      ks = np.array(ks)
      kstar = int(np.argmax(ks < 0.1) + 1) if (ks < 0.1).any() else 0
      s_perp = (xi @ gvec) % 1.0; s_perp = min(s_perp, 1 - s_perp)      # ||<xi,g>||
      g_par = (e_par @ gvec) % l1; g_par = min(g_par, l1 - g_par)        # parallel coordinate mod |u|
      rows.append(dict(J=int(jf[i]), l1=float(l1), gabs=float(ks[0]), kstar=kstar,
                       perp=float(s_perp), par=float(g_par), ks=[float(v) for v in ks]))
Jm = 2 * np.pi / (3 * np.sqrt(3)) / (2 * np.pi * mu)
hist = {}
for r in rows: hist[r['kstar']] = hist.get(r['kstar'], 0) + 1
N = N1 * REPS
out = dict(mu=mu, N=N, n_facet=len(rows), P=len(rows) / N, Jmin=Jm, hist_kstar=hist,
           perp_med=float(np.median([r['perp'] for r in rows])) if rows else None,
           perp_times_J_med=float(np.median([r['perp'] * r['J'] for r in rows])) if rows else None,
           par_med=float(np.median([r['par'] for r in rows])) if rows else None,
           gabs_med=float(np.median([r['gabs'] for r in rows])) if rows else None,
           l1_min=float(min(r['l1'] for r in rows)) if rows else None,
           frac_perp_lt_1overJ=float(np.mean([r['perp'] * r['J'] < 1 for r in rows])) if rows else None,
           frac_par_lt_mu=float(np.mean([r['par'] < 5 * mu for r in rows])) if rows else None,
           rows=rows[:400], t=time.time() - t)
json.dump(out, open(outf, 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'rows'}))
