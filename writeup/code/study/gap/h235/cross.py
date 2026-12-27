"""h235: cross-tabulate curvature visibility (D_s = gamma*ell_s^2 >= 1) against the narrow/resolved cut.

Section 234's narrow cut is k > k_1(gamma) = 0.44 gamma^(-1/6).  The derivation in PREDICTION.txt says a
single-shear stretch bends by D_s ~ 0.22 K_0/k^2 >= 1 iff k <~ 0.47 sqrt(K_0) = 0.5 gamma^(-1/6).
Both thresholds are the SAME scale gamma^(-1/6).  This script measures whether they coincide:
the fitted c in "D_s >= 1 iff k <= c gamma^(-1/6)", and the mass shares in the four cells of the table.
"""
import json
import sys
import numpy as np


def psi(u):
    return np.mod(u, 1.0) - 0.5


def one_Y(Y):
    X = int(np.sqrt(Y) / 2)
    x = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    xf = x.astype(np.float64)
    bp = (Y % (x * x)) / (xf ** 2)
    al = (Y % x) / xf
    g = Y / xf ** 3
    K0 = 1.1447 * g ** (-1.0 / 3.0)
    kmax = int(np.ceil(1.25 * K0.max())) + 2
    best = np.full(x.shape, np.inf)
    kbest = np.zeros(x.shape, dtype=np.int64)
    for k in range(1, kmax + 1):
        t = np.mod(k * bp, 1.0)
        v = k * k * g + np.minimum(t, 1.0 - t)
        upd = v < best
        best[upd] = v[upd]
        kbest[upd] = k
    b = best
    ind = (al >= 1.0 - b).astype(np.int8)
    jbest = np.rint(kbest * bp).astype(np.int64)
    t_col = np.abs(psi(al) - psi(al + b))

    chg = (kbest[1:] != kbest[:-1]) | (jbest[1:] != jbest[:-1])
    starts = np.concatenate(([0], np.nonzero(chg)[0] + 1))
    ends = np.concatenate((starts[1:], [x.size]))
    ell = (ends - starts).astype(np.float64)
    gs = g[starts]; ks = kbest[starts].astype(np.float64)
    D = gs * ell ** 2
    k1 = 0.44 * gs ** (-1.0 / 6.0)
    cs = np.concatenate(([0.0], np.cumsum(t_col)))
    mass = cs[ends] - cs[starts]
    cv = np.concatenate(([0], np.cumsum(ind)))
    vts = (cv[ends] - cv[starts]).astype(float)

    curved = D >= 1.0
    narrow = ks > k1
    tot_m = mass.sum(); tot_c = ell.sum(); tot_v = vts.sum()

    def cell(cur, nar):
        s = (curved == cur) & (narrow == nar)
        return [float(s.sum()), float(ell[s].sum() / tot_c), float(mass[s].sum() / tot_m),
                float(vts[s].sum() / tot_v) if tot_v else 0.0]

    # fitted threshold: largest k (in units of gamma^(-1/6)) that is still curved, and smallest that is not
    u = ks * gs ** (1.0 / 6.0)
    out = {
        "Y": Y, "ncol": int(x.size), "n_stretch": int(ell.size),
        "tab_curved_narrow": cell(True, True), "tab_curved_resolved": cell(True, False),
        "tab_flat_narrow": cell(False, True), "tab_flat_resolved": cell(False, False),
        "u_max_curved": float(u[curved].max()) if curved.any() else 0.0,
        "u_med_curved": float(np.median(u[curved])) if curved.any() else 0.0,
        "u_min_flat": float(u[~curved].min()) if (~curved).any() else 0.0,
        "u_med_flat": float(np.median(u[~curved])),
        "k1_mean": float(k1.mean()), "mass_share_narrow": float(mass[narrow].sum() / tot_m),
        "col_share_narrow": float(ell[narrow].sum() / tot_c),
        "vtx_share_narrow": float(vts[narrow].sum() / tot_v) if tot_v else 0.0,
        "mass_share_curved": float(mass[curved].sum() / tot_m),
        "V": int(ind.sum()), "mu": float(b.sum()),
    }
    return out


def run(e, nY, seed):
    rng = np.random.default_rng(seed)
    base = 10 ** e
    Ys = base + rng.integers(0, int(0.2 * base), size=nY)
    rows = [one_Y(int(Y)) for Y in Ys]
    agg = {}
    for key in rows[0]:
        if key in ("Y",):
            continue
        v0 = rows[0][key]
        if isinstance(v0, list):
            arr = np.array([r[key] for r in rows], dtype=float)
            agg[key] = [[float(arr[:, i].mean()), float(arr[:, i].std(ddof=1) / np.sqrt(len(rows)))] for i in range(arr.shape[1])]
        else:
            arr = np.array([r[key] for r in rows], dtype=float)
            agg[key] = [float(arr.mean()), float(arr.std(ddof=1) / np.sqrt(len(rows)))]
    return agg, rows


if __name__ == "__main__":
    e = int(sys.argv[1]); nY = int(sys.argv[2]); seed = int(sys.argv[3])
    agg, rows = run(e, nY, seed)
    json.dump({"agg": agg, "rows": rows}, open("x%d.json" % e, "w"), indent=1)
    keys = ["n_stretch", "tab_curved_narrow", "tab_curved_resolved", "tab_flat_narrow", "tab_flat_resolved",
            "u_max_curved", "u_med_curved", "u_min_flat", "u_med_flat", "k1_mean",
            "mass_share_narrow", "col_share_narrow", "vtx_share_narrow", "mass_share_curved"]
    for k in keys:
        v = agg[k]
        if isinstance(v[0], list):
            print("%-22s" % k, " ".join("%8.4f+-%.4f" % (a, b) for a, b in v))
        else:
            print("%-22s %10.4f +- %.4f" % (k, v[0], v[1]))
