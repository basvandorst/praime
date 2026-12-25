"""Variant: exact lattice phase structure along the lines of one direction: on consecutive lines (intercept step 1/q)
the lattice points shift by a fixed amount s (= p'^{-1}/q mod 1, equidistributed over directions): theta_m = theta_0 + m s.
Compare with the independent-phase model (model.py). Also MC estimate of I and c'."""
import numpy as np, json
from math import pi
def run(N=4_000_000, lmax=400.0, seed=2, rotation=True):
    rng = np.random.default_rng(seed)
    lam = lmax * rng.random(N) ** 1.5; phi = rng.random(N)
    th0 = rng.random(N); s = rng.random(N)
    done = np.zeros(N, bool); rho = []; npts = []
    for m in range(400):
        idx = np.nonzero(~done)[0]
        if len(idx) == 0: break
        l = lam[idx]; f = phi[idx]
        W = 2 * np.sqrt(2 * (m + f) / l)
        theta = (th0[idx] + m * s[idx]) % 1.0 if rotation else rng.random(len(idx))
        kmin = np.floor(-W / 2 - theta) + 1; kmax = np.ceil(W / 2 - theta) - 1
        cnt = np.maximum(0, kmax - kmin + 1).astype(int)
        done[idx[cnt >= 1]] = True
        edge = cnt >= 2; e = idx[edge]
        if len(e):
            vlo = theta[edge] + kmin[edge]; vhi = theta[edge] + kmax[edge]
            sc = 2 ** (1 / 3) * l[edge] ** (-1 / 3)
            rho.append(((m + f[edge]) - l[edge] * vlo ** 2 / 2) * sc); rho.append(((m + f[edge]) - l[edge] * vhi ** 2 / 2) * sc)
            npts.append(cnt[edge])
    rho = np.concatenate(rho); npts = np.concatenate(npts)
    I = len(npts) / N * 1.5 * lmax ** (2 / 3); cp = 2 ** (1 / 3) * 2 / pi ** 2 * I
    return dict(I=I, cprime=cp, mean=float(rho.mean()), median=float(np.median(rho)), q90=float(np.quantile(rho, .9)),
                q99=float(np.quantile(rho, .99)), max=float(rho.max()), pts_per_edge=float(npts.mean()), frac2=float((npts == 2).mean()),
                density0=float((rho < 0.02).mean() / 0.02), one_over_cprime=1 / cp,
                hist4=(np.histogram(rho, bins=20, range=(0, 2.2))[0][:4] / len(rho)).round(4).tolist()), rho
out = {}
for rot in (False, True):
    o, rho = run(rotation=rot); out["rotation" if rot else "independent"] = o
    np.save(f"model2_rho_{'rot' if rot else 'ind'}.npy", rho)
print(json.dumps(out, indent=1))
