"""h206: idea 3, Gallagher-Sobolev in the real variable Y.

Measures, on a band block B = (X, 2X] at Y0, over a real window (Y0, Y0+H]:
  - the number of wraps of alpha_x = {Y/x} and the number of crossings of the vertex
    indicator ind_x = 1[alpha_x >= a_x],
  - the band-divisor sum sum_{Y0 < m <= Y0+H} d_B(m) (the prediction P1),
  - the total variation of the model count Vmod and of Ctilt,
  - sup, mean and the integer-point max of the fluctuation S.
Registered predictions: PREDICTION.txt (REGISTERED.sha256).
"""
import json
import math
import sys

import numpy as np

CP = 0.692543          # c' of the vertex law
K0C = 1.1447           # K_0 = K0C * gamma^(-1/3)


def indicators(Y, x, wmax):
    """ind_x, a_x, gamma_x at real Y for the integer array x. wmax = max k tried."""
    g = Y / x**3.0
    bp = np.mod(Y / x**2.0, 1.0)
    al = np.mod(Y / x, 1.0)
    best = np.full(x.shape, np.inf)
    for k in range(1, wmax + 1):
        t = np.mod(k * bp, 1.0)
        nk = np.minimum(t, 1.0 - t)
        best = np.minimum(best, k * k * g + nk)
    a = 1.0 - best
    return (al >= a).astype(np.int8), a, g, al


def psi(u):
    return u - np.floor(u) - 0.5


def divisor_sum_block(Y0, H, X):
    """sum_{Y0 < m <= Y0+H} d_B(m), B = (X, 2X]: pairs (x, m) with x | m, X < x <= 2X."""
    lo, hi = Y0, Y0 + H
    tot = 0
    per_x = {}
    for x in range(X + 1, 2 * X + 1):
        n = math.floor(hi / x) - math.floor(lo / x)
        if n:
            per_x[x] = n
            tot += n
    return tot, per_x


def run(Y0, X, grid, H, label, fine=True):
    x = np.arange(X + 1, 2 * X + 1, dtype=np.float64)
    gmin = Y0 / (2.0 * X) ** 3
    wmax = int(math.ceil(3 * K0C * gmin ** (-1 / 3.0)))
    Ys = Y0 + np.arange(grid + 1) * (H / grid)
    S = np.empty(grid + 1)
    CT = np.empty(grid + 1)
    wraps = 0
    cross = 0
    cross_nowrap = 0
    prev_ind = None
    prev_al = None
    rho_sum = None
    for i, Y in enumerate(Ys):
        ind, a, g, al = indicators(Y, x, wmax)
        rho = CP * g ** (1 / 3.0)
        S[i] = ind.sum() - rho.sum()
        CT[i] = psi(Y / x - a).sum()
        if prev_ind is not None:
            w = al < prev_al                      # alpha wrapped between the two grid points
            c = ind != prev_ind
            wraps += int(w.sum())
            cross += int(c.sum())
            cross_nowrap += int((c & ~w).sum())
        prev_ind, prev_al = ind, al
        if rho_sum is None:
            rho_sum = rho.sum()
    dsum, per_x = divisor_sum_block(Y0, H, X)
    # wraps per x, compared with the divisor count per x
    tv_V = float(np.abs(np.diff(S + 0)).sum())      # S moves only by indicator jumps + smooth rho drift
    tv_ind = cross                                   # exact count of indicator flips
    tv_CT = float(np.abs(np.diff(CT)).sum())
    smooth_pred = H * float(np.sum(1.0 / x))
    ints = [i for i, Y in enumerate(Ys) if abs(Y - round(Y)) < 0.5 * H / grid]
    Sc = S - S.mean()
    out = dict(
        label=label, Y0=Y0, X=X, H=H, grid=grid, wmax=wmax,
        Y13=Y0 ** (1 / 3.0), mu_block=CP * math.log(2) * Y0 ** (1 / 3.0),
        rho_sum=rho_sum,
        wraps=wraps, divisor_sum=dsum, crossings=cross, crossings_nowrap=cross_nowrap,
        H_ln2=H * math.log(2), sum_inv_x_times_H=smooth_pred,
        tv_ind=tv_ind, tv_CT=tv_CT,
        S_min=float(S.min()), S_max=float(S.max()), S_mean=float(S.mean()),
        S_sup_abs=float(np.abs(Sc).max()), S_mean_abs=float(np.abs(Sc).mean()),
        S_int_max=float(np.abs(Sc[ints]).max()) if ints else None,
        n_int_points=len(ints),
        K0_at_X=K0C * (Y0 / X**3) ** (-1 / 3.0), K0_at_2X=K0C * (Y0 / (2 * X) ** 3) ** (-1 / 3.0),
        x_over_K0=float(X / (K0C * (Y0 / X**3) ** (-1 / 3.0))),
        ratio_trunc_over_admissible=float((Y0 ** (1 / 3.0) / K0C) / H),
        S_first=float(S[0]), S_last=float(S[-1]),
    )
    return out, S, CT


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "fine"
    res = []
    if which == "fine":
        for Y0, X, G in [(10**8, 5000, 4000), (10**8, 3600, 4000), (10**9, 15811, 1500)]:
            H = 0.346 * Y0 ** (1 / 3.0)
            o, S, CT = run(Y0, X, G, H, f"fine Y={Y0} X={X}")
            res.append(o)
            np.save(f"S_{Y0}_{X}.npy", S)
            print(json.dumps(o, indent=1))
    else:
        # ten windows, coarser grid: mean vs sup, autocorrelation at lag H
        Y0, X = 10**8, 5000
        H = 0.346 * Y0 ** (1 / 3.0)
        o, S, CT = run(Y0, X, 6400, 20 * H, "coarse Y=1e8 X=5000 (20 windows, step 0.50)")
        np.save("S_long_1e8_5000.npy", S)
        res.append(o)
        print(json.dumps(o, indent=1))
    json.dump(res, open(f"res_{which}.json", "w"), indent=1)
