"""h235 P2-P6: shear stretches (maximal runs of a constant minimiser pair (k,j)) and their curvature.

Top octave x in (X, 2X], X = floor(sqrt(Y)/2).  Integer-exact beta' = (Y mod x^2)/x^2, alpha = (Y mod x)/x.
Minimiser k_x = argmin_{k>=1} (k^2 gamma + ||k beta'||), j_x = round(k_x beta').  A shear stretch is a maximal
run of consecutive x with (k,j) constant; ell_s its length; D_s = gamma * ell_s^2 its deviation from the
tangent in lattice units.  Mass proxy per column: |psi(alpha) - psi(alpha + b)|, b = min value (section 257).
Cross-checks the indicator against gap/h210/safe.py (P2).
"""
import json
import sys
import numpy as np

sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h210")
from safe import best_exact  # noqa: E402


def psi(u):
    return np.mod(u, 1.0) - 0.5


def one_Y(Y, check_safe=False):
    X = int(np.sqrt(Y) / 2)
    x = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    xf = x.astype(np.float64)
    bp = (Y % (x * x)) / (x.astype(np.float64) ** 2)   # exact numerator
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
    # stopping guarantee: any k > kmax has k^2 gamma >= best
    guarantee = bool(np.all(best <= (kmax * kmax) * g))
    b = best
    a = 1.0 - best
    ind = (al >= a).astype(np.int8)
    jbest = np.rint(kbest * bp).astype(np.int64)
    t_col = np.abs(psi(al) - psi(al + b))

    res = {"Y": Y, "X": X, "ncol": int(x.size), "guarantee": guarantee, "kmax_used": kmax,
           "K0_foot": float(K0[0]), "K0_top": float(K0[-1]), "mu": float(b.sum()),
           "V": int(ind.sum())}
    if check_safe:
        ind2, a2, _, _, nrep, wmax = best_exact(Y, xf)
        res["safe_diff_cols"] = int(np.count_nonzero(ind != ind2))
        res["safe_max_da"] = float(np.max(np.abs(a - a2)))

    # maximal runs of constant (k,j)
    key_change = (kbest[1:] != kbest[:-1]) | (jbest[1:] != jbest[:-1])
    starts = np.concatenate(([0], np.nonzero(key_change)[0] + 1))
    ends = np.concatenate((starts[1:], [x.size]))
    ell = (ends - starts).astype(np.float64)
    gs = g[starts]
    K0s = K0[starts]
    ks = kbest[starts].astype(np.float64)
    D = gs * ell ** 2
    # mass per stretch
    cs = np.concatenate(([0.0], np.cumsum(t_col)))
    mass = cs[ends] - cs[starts]
    tot_mass = float(t_col.sum())

    big = D >= 1.0
    res.update({
        "n_stretch": int(ell.size),
        "mean_ell": float(ell.mean()), "median_ell": float(np.median(ell)),
        "mean_ell_over_K0foot": float(ell.mean() / K0[0]),
        "median_ellk_over_K02": float(np.median(ell * ks / K0s ** 2)),
        "median_D": float(np.median(D)), "mean_D": float(D.mean()),
        "median_D_K0": float(np.median(D * K0s)),
        "frac_D_ge_1": float(big.mean()),
        "col_share_D_ge_1": float(ell[big].sum() / ell.sum()),
        "mass_share_D_ge_1": float(mass[big].sum() / tot_mass) if tot_mass > 0 else 0.0,
        "max_k_of_D_ge_1": float(ks[big].max()) if big.any() else 0.0,
        "sqrtK0_foot": float(np.sqrt(K0[0])),
        "n_stretch_over_Y13": float(ell.size / Y ** (1.0 / 3.0)),
        "median_k": float(np.median(ks)), "mean_k": float(ks.mean()),
        "tot_mass": tot_mass,
    })
    # k <= sqrt(K0) share (the resolved stretches that can see curvature)
    sel = ks <= 3.0 * np.sqrt(K0s)
    res["col_share_k_le_3sqrtK0"] = float(ell[sel].sum() / ell.sum())
    res["mass_share_k_le_3sqrtK0"] = float(mass[sel].sum() / tot_mass) if tot_mass > 0 else 0.0
    return res


def run(e, nY, seed, check_safe=False):
    rng = np.random.default_rng(seed)
    base = 10 ** e
    Ys = base + rng.integers(0, int(0.2 * base), size=nY)
    rows = [one_Y(int(Y), check_safe=(check_safe and i == 0)) for i, Y in enumerate(Ys)]
    agg = {}
    for key in rows[0]:
        if key in ("Y", "X", "guarantee", "safe_diff_cols", "safe_max_da"):
            continue
        vals = np.array([r[key] for r in rows], dtype=float)
        agg[key] = [float(vals.mean()), float(vals.std(ddof=1) / np.sqrt(len(vals)))] if len(vals) > 1 else [float(vals[0]), 0.0]
    agg["_e"] = e
    agg["_nY"] = nY
    agg["_guarantee_all"] = all(r["guarantee"] for r in rows)
    if check_safe:
        agg["_safe_diff_cols"] = rows[0].get("safe_diff_cols")
        agg["_safe_max_da"] = rows[0].get("safe_max_da")
    return agg, rows


if __name__ == "__main__":
    e = int(sys.argv[1]); nY = int(sys.argv[2]); seed = int(sys.argv[3])
    chk = len(sys.argv) > 4 and sys.argv[4] == "check"
    agg, rows = run(e, nY, seed, check_safe=chk)
    print(json.dumps({k: v for k, v in agg.items() if not k.startswith("_") or k.startswith("_")}, indent=1)[:4000])
    json.dump({"agg": agg, "rows": rows}, open("c%d.json" % e, "w"), indent=1)
