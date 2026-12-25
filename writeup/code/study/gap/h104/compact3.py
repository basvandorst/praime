#!/usr/bin/env python3
"""Referee sampler for the 3-d facet model of h78/h93 (own code).
Haar unimodular L in R^2, uniform translation tau and glue g, uniform depth phase phi; rho_j^2 = 2(j+phi) mu;
coset j = tau + j g + L; J = first j with a coset point in D(0, rho_j); facet iff >= 3 non-collinear coset-J points in D_J.
Records P_facet, split by rho_J <= 1 (compact) / > 1 (thin). Lattices with ell_1 <= 1/2 cannot carry a compact facet
(three non-collinear points in a disc of radius <= 1 force ell_1 >= 1/2); for those the sampler only decides
whether J is reached with rho_J <= 1 (not a compact facet) and otherwise counts them as thin-or-empty; the thin facet
count is therefore only for ell_1 > 1/2 lattices... no: we restrict the THIN count to what the 49-offset window can
see and report compact P exactly, thin P as a lower bound (flagged).
usage: compact3.py mu nsamples seed
"""
import sys, json, math
import numpy as np

mu = float(sys.argv[1]); n = int(sys.argv[2]); seed = int(sys.argv[3])
rng = np.random.default_rng(seed)
a, b = math.sqrt(3) / 2, 100.0
m = int(n * 1.6) + 1000
x = rng.uniform(-0.5, 0.5, m); u = rng.uniform(0, 1, m); y = 1.0 / (1 / a - u * (1 / a - 1 / b))
keep = x * x + y * y >= 1; x = x[keep][:n]; y = y[keep][:n]; n = len(x)
s = 1 / np.sqrt(y)
B = np.stack([np.stack([s, np.zeros(n)], 1), np.stack([s * x, s * y], 1)], 1)
ell1 = s
act = ell1 > 0.5
tau = rng.uniform(0, 1, (n, 2)); g = rng.uniform(0, 1, (n, 2)); phi = rng.uniform(0, 1, n)
off = np.array([(i, k) for i in range(-3, 4) for k in range(-3, 4)], dtype=float)
compact_facets = 0; compact_J_nonfacet = 0; thin_reached = 0; unresolved = 0
rhoJ_list = []
idx = np.nonzero(act)[0]
jmax = int(math.ceil(1.0 / (2 * mu))) + 2  # rho_j <= 1 needs 2(j+phi) mu <= 1
for ch in range(0, len(idx), 60000):
    ii = idx[ch:ch + 60000]
    Bi = B[ii]; alive = np.ones(len(ii), bool)
    for j in range(0, jmax + 1):
        rho = np.sqrt(2 * (j + phi[ii]) * mu)
        if rho.min() > 1.0 + 1e-12:
            break
        tj = tau[ii] + j * g[ii]
        c0 = np.round(-tj)
        C = c0[:, None, :] + tj[:, None, :] + off[None, :, :]
        P = np.einsum('mkj,mji->mki', C, Bi)
        r = np.sqrt((P ** 2).sum(-1))
        inside = (r < rho[:, None]) & alive[:, None] & (rho[:, None] <= 1.0)
        cnt = inside.sum(1)
        hit = np.nonzero(cnt >= 1)[0]
        for q in hit:
            alive[q] = False
            if cnt[q] >= 3:
                pts = C[q][inside[q]]
                d = pts[1:] - pts[0]
                if np.linalg.matrix_rank(d, tol=1e-9) == 2:
                    compact_facets += 1; rhoJ_list.append(float(rho[q]))
                    continue
            compact_J_nonfacet += 1
    thin_reached += int(alive.sum())
res = dict(mu=mu, n=n, seed=seed, frac_ell1_gt_half=float(act.mean()), compact_facets=compact_facets,
           P_compact=compact_facets / n, err=math.sqrt(max(compact_facets, 1)) / n,
           compact_J_nonfacet=compact_J_nonfacet, reached_rho_gt_1_among_ell1_gt_half=thin_reached,
           rhoJ_quantiles=[float(v) for v in np.quantile(rhoJ_list, [0.1, 0.5, 0.9])] if rhoJ_list else None)
json.dump(res, open(f'/tmp/claude-1000/s/369893850648/scratchpad/gapH104/compact3_{mu}_{seed}.json', 'w'), indent=1)
print(json.dumps(res))
