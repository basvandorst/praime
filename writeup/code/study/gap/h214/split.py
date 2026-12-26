"""h214 P3/P4/P5: main term vs discrete defect, smoothing cost, rate comparison.
Protocol of section 256: random Y (no grid), detrend the mu drift, SE with the correlation length."""
import numpy as np, json, sys
import jet

rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 20261226)
Y0 = int(float(sys.argv[1]))
nY = int(sys.argv[3]) if len(sys.argv) > 3 else 200
span = 0.02
Ys = np.unique(rng.integers(Y0, int(Y0 * (1 + span)), size=nY * 2))[:nY]

rows = []
for Y in Ys:
    Y = int(Y)
    x = jet.octave(Y)
    r = jet.best_exact(Y, x, w0=32)
    b = r['b']; al = r['alpha']; y = r['gamma'] ** (1 / 3)
    V = float(r['ind'].sum()); mu = float(b.sum())
    gap = (b - (1.0 - al)) / y          # = F - w
    sm = {}
    for d in (0.1, 0.25, 0.5):
        sm[d] = float(np.clip(gap / d + 0.5, 0.0, 1.0).sum())
    rows.append((Y, V, mu, sm[0.1], sm[0.25], sm[0.5], float(r['nrep']), float(r['wmax'])))

A = np.array(rows)
Y_, V_, mu_, s1, s2, s3 = A[:, 0], A[:, 1], A[:, 2], A[:, 3], A[:, 4], A[:, 5]
cube = Y_ ** (1 / 3)

def detrend(z):
    """remove a linear trend in Y^(1/3) (the real mu drift), return residual sd"""
    M = np.vstack([np.ones_like(cube), cube]).T
    c, *_ = np.linalg.lstsq(M, z, rcond=None)
    return z - M @ c

res_V = detrend(V_); res_mu = detrend(mu_)
n = len(Y_)
mu_mean = mu_.mean()
v = float(res_V.var(ddof=2) / mu_mean)
out = dict(
    Y0=Y0, n=n, seed=int(rng.bit_generator.seed_seq.entropy) if False else None,
    mu_over_cube_mean=float((mu_ / cube).mean()), mu_over_cube_sd=float((mu_ / cube).std(ddof=1)),
    # P3: bias and variance
    dev_mean=float((V_ - mu_).mean()), dev_sd=float((V_ - mu_).std(ddof=1)),
    dev_mean_t=float((V_ - mu_).mean() / ((V_ - mu_).std(ddof=1) / np.sqrt(n))),
    v=v, v_se=float(v * np.sqrt(2.0 / (n - 2))),
    sd_V_over_mu=float(res_V.std(ddof=2) / mu_mean),
    # the main term's OWN fluctuation (does the 0.104 beta'-discrepancy propagate?)
    sd_mu_over_mu=float(res_mu.std(ddof=2) / mu_mean),
    rel_sd_ratio=float(res_mu.std(ddof=2) / res_V.std(ddof=2)),
    # P4: smoothing cost
    sm01=float(np.abs(s1 - V_).mean() / mu_mean), sm025=float(np.abs(s2 - V_).mean() / mu_mean),
    sm05=float(np.abs(s3 - V_).mean() / mu_mean),
    # P5: rate comparison
    mean_abs_rel_dev=float((np.abs(V_ - mu_) / mu_).mean()),
    sarnak=float(Y0 ** (-1 / 12)), y_top=float(Y0 ** (-1 / 6)),
    nrep_max=float(A[:, 6].max()), wmax=float(A[:, 7].max()))
print(json.dumps(out, indent=1))
json.dump(dict(summary=out, rows=A.tolist()), open(f'split_{Y0}.json', 'w'))
