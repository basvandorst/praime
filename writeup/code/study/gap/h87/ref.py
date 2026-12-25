"""Referee numerics for h78/PROOF.md.
usage: ref.py mu N_log2 seed out.json
(a) P_facet with the h58 sampler (fresh seed);
(b) Fourier confinement: for each facet, min over dual xi (0<|xi|<=3) of ||<xi,g>|| times J;
(c) Lemma 5/6 mechanism: torsion coordinate alpha'' of the minimising primitive xi_0 on facets vs random g.
"""
import numpy as np, sys, json, time, math
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h58')
import qmc as Q
from scipy.stats import qmc
mu = float(sys.argv[1]); L = int(sys.argv[2]); seed = int(sys.argv[3]); outf = sys.argv[4]
N = 2 ** L
t = time.time()
sob = qmc.Sobol(d=7, scramble=True, seed=seed); U = sob.random(N)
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
nf = int((facet & fast).sum()); P = nf / N
print(f"mu={mu} N={N} facets={nf} P={P:.4e} se={math.sqrt(P*(1-P)/N):.1e} t={time.time()-t:.0f}s", flush=True)

def egcd(a, b):
    if b == 0: return (a, 1, 0)
    g, x1, y1 = egcd(b, a % b); return (g, y1, x1 - (a // b) * y1)

def analyse(i, gg0, gg1):
    xi_, yi = x[i], y[i]; sy = math.sqrt(yi)
    b1 = np.array([1 / sy, 0.0]); b2 = np.array([xi_ / sy, sy])
    B = np.stack([b1, b2], 1); D = np.linalg.inv(B).T      # dual basis columns
    best = None
    for a in range(-6, 7):
        for b in range(-6, 7):
            if a == 0 and b == 0: continue
            xi = a * D[:, 0] + b * D[:, 1]; nx = math.hypot(*xi)
            if nx > 3.0: continue
            fr = (a * gg0 + b * gg1) % 1.0; fr = min(fr, 1 - fr)
            if best is None or fr < best[0]: best = (fr, a, b, nx)
    fr, a, b, nx = best
    g_ = math.gcd(abs(a), abs(b)); a0, b0 = a // g_, b // g_; n = g_
    xi0 = a0 * D[:, 0] + b0 * D[:, 1]; nxi0 = math.hypot(*xi0)
    u0 = -b0 * b1 + a0 * b2; e_ = u0 / math.hypot(*u0)
    _, c, d = egcd(a0, b0)   # a0 c + b0 d = 1
    v = c * b1 + d * b2
    gvec = gg0 * b1 + gg1 * b2
    sig = n * (a0 * gg0 + b0 * gg1); p = round(sig)
    gp = math.gcd(n, abs(p)) if p != 0 else n
    npr = n // gp; ppr = p * npr // n
    alpha = (npr * (gvec @ e_) - ppr * (v @ e_)) % nxi0
    tors = min(min((k * alpha) % nxi0, nxi0 - (k * alpha) % nxi0) / nxi0 for k in range(1, 11))
    return fr, nx, n, nxi0, tors

rows = []
idx = np.where(facet & fast)[0]
for i in idx:
    fr, nx, n, nxi0, tors = analyse(i, g0[i], g1[i])
    J = int(jf[i]); rhoJ = math.sqrt(2 * (J + phi[i]) * mu)
    rows.append(dict(J=J, rhoJ=rhoJ, l1=float(1 / math.sqrt(y[i])), perpJ=fr * J, xi_norm=nx, n=n, tors=tors))
# control: random g on random facet lattices (same L, fresh g) and on random samples
rng = np.random.default_rng(seed + 7)
ctrl = []
for i in idx[:2000]:
    fr, nx, n, nxi0, tors = analyse(i, rng.random(), rng.random())
    J = int(jf[i]); ctrl.append(dict(perpJ=fr * J, tors=tors))
def q(v, p): return float(np.quantile(v, p)) if len(v) else None
pj = [r['perpJ'] for r in rows]; cj = [r['perpJ'] for r in ctrl]
tr = [r['tors'] for r in rows]; tc = [r['tors'] for r in ctrl]
comp = [r for r in rows if r['rhoJ'] <= 1.0]
out = dict(mu=mu, N=N, facets=nf, P=P, se=math.sqrt(P * (1 - P) / N), medJ=q([r['J'] for r in rows], .5),
           perpJ_med=q(pj, .5), perpJ_90=q(pj, .9), perpJ_max=max(pj) if pj else None, frac_perpJ_le1=float(np.mean(np.array(pj) <= 1)) if pj else None,
           ctrl_perpJ_med=q(cj, .5), ctrl_perpJ_90=q(cj, .9), ctrl_frac_le1=float(np.mean(np.array(cj) <= 1)) if cj else None,
           tors_med=q(tr, .5), tors_90=q(tr, .9), ctrl_tors_med=q(tc, .5), ctrl_tors_90=q(tc, .9),
           n_compact=len(comp), compact_perpJ_max=max(r['perpJ'] for r in comp) if comp else None,
           l1_min=min(r['l1'] for r in rows) if rows else None, rhoJ_max=max(r['rhoJ'] for r in rows) if rows else None,
           t=time.time() - t, rows=rows[:300])
json.dump(out, open(outf, 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'rows'}))
