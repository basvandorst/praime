# gapH134 item 3: structure of Phi(alpha, beta'; gamma) in alpha at fixed beta': components, monotonicity,
# exact threshold a(beta'), and the number of linear pieces P' of a over beta' in [0,1).
import math, sys, json, numpy as np
rng = np.random.default_rng(134)

def phi_vec(alphas, bp, gamma, W):
    ks = np.arange(-W, W + 1)
    c = -ks * bp + ks * ks * gamma                      # c_k
    ys = np.floor(alphas[:, None] + c[None, :])          # heights, shape (nalpha, 2W+1)
    y0 = ys[:, W][:, None]
    kl = ks[:W]; kr = ks[W + 1:]
    left = ((y0 - ys[:, :W]) / (-kl)[None, :]).max(axis=1)
    right = ((ys[:, W + 1:] - y0) / kr[None, :]).min(axis=1)
    return left < right - 1e-9

res = {}
for R in [5.7, 45.0, 128.0, 362.0]:
    gamma = 4 / R ** 2; W = int(1.5 * R) + 3
    nsec = 100 if R <= 128 else 40
    alphas = np.arange(2000) / 2000
    comps = []; mono_fail = 0; lens = []
    for s in range(nsec):
        bp = rng.random()
        ph = phi_vec(alphas, bp, gamma, W).astype(int)
        # components on the circle
        d = np.diff(np.concatenate([ph, ph[:1]]))
        ncomp = int((d == 1).sum()) if ph.any() and not ph.all() else (1 if ph.all() else 0)
        comps.append(ncomp)
        # monotone nondecreasing on [0,1)?
        if (np.diff(ph) < 0).any(): mono_fail += 1
        lens.append(ph.mean())
    # exact threshold a(beta') and pieces: candidates alpha_k = 1 - {c_k}; a = min candidate with Phi true (monotone)
    nb = 8000 if R <= 45 else 3000
    bps = np.arange(nb) / nb
    a_vals = np.empty(nb)
    ks = np.arange(-W, W + 1)
    for i, bp in enumerate(bps):
        c = -ks * bp + ks * ks * gamma
        cand = np.concatenate([[0.0], (1 - np.mod(c, 1.0)) % 1.0])
        cand = np.unique(cand)
        ph = phi_vec(cand + 1e-12, bp, gamma, W)
        a_vals[i] = cand[ph][0] if ph.any() else np.nan   # nan: never a vertex
    h = 1 / nb
    da = np.diff(a_vals) / h
    sl = np.round(da)
    lin = np.abs(da - sl) < 1e-6 * nb
    # pieces: count changes of slope among linear steps, plus jumps (non-linear steps), plus nan transitions
    jumps = int((~lin & ~np.isnan(da)).sum())
    slope_changes = int((np.diff(sl[lin]) != 0).sum())
    nan_trans = int((np.diff(np.isnan(a_vals).astype(int)) != 0).sum())
    Pp = jumps + slope_changes + nan_trans
    var_a = float(np.nansum(np.abs(np.diff(a_vals))))
    res[str(R)] = dict(W=W, gamma=gamma, sections=nsec, components_hist={str(k): int(v) for k, v in zip(*np.unique(comps, return_counts=True))},
                       monotone_failures=mono_fail, mean_rho=float(np.mean(lens)), cprime_g13=0.692543 * gamma ** (1 / 3),
                       pieces=Pp, jumps=jumps, slope_changes=slope_changes, never_frac=float(np.isnan(a_vals).mean()),
                       var_a=var_a, max_abs_slope=float(np.nanmax(np.abs(sl[lin]))) if lin.any() else None,
                       pieces_over_R=Pp / R, pieces_over_R2=Pp / R ** 2, pieces_over_R23=Pp / R ** (2 / 3))
    print(R, res[str(R)])
json.dump(res, open("interval.json", "w"), indent=1)
