"""h208 P1/P2/P5: the exact pairing structure of the vertex indicator in the Y variable.

Lemma P: with a_x frozen, ind_x = 1[{Y/x} >= a_x] is the indicator of the union of
[(n + a_x)x, (n+1)x): one up-crossing per period at distance L_x = (1-a_x)x before the
wrap (the down-crossing at the multiple of x). Checked per x on a fine grid; plus the
fraction of pairs that a window of length H contains, and the motion of a_x.
"""
import json, math, sys
import numpy as np
sys.path.insert(0, "/home/bas/praime/writeup/code/study/gap/h206")
from real_window import indicators, K0C, CP            # unchanged definitions

def run(Y0, X, H, grid):
    x = np.arange(X + 1, 2 * X + 1, dtype=np.float64)
    gmin = Y0 / (2.0 * X) ** 3
    wmax = int(math.ceil(3 * K0C * gmin ** (-1 / 3.0)))
    ind0, a0, g0, al0 = indicators(Y0, x, wmax)
    indH, aH, gH, alH = indicators(Y0 + H, x, wmax)
    L = (1.0 - a0) * x                                   # predicted pair span, per x
    # per-x crossing counts on a fine grid
    up = np.zeros(x.shape, np.int32); dn = np.zeros(x.shape, np.int32)
    wr = np.zeros(x.shape, np.int32)
    prev = None
    for i in range(grid + 1):
        Y = Y0 + i * (H / grid)
        ind, a, g, al = indicators(Y, x, wmax)
        if prev is not None:
            pind, pal = prev
            w = al < pal
            wr += w
            up += (ind > pind); dn += (ind < pind)
        prev = (ind, al)
    dv = np.array([math.floor((Y0 + H) / xi) - math.floor(Y0 / xi)
                   for xi in range(X + 1, 2 * X + 1)], dtype=np.int32)
    # L_x measured: for each x with a wrap, the wrap sits at the next multiple of x after Y0;
    # the up-crossing of that period is at wrap - L_x. Check the indicator at wrap - L_x -+ eps.
    nxt = np.ceil(Y0 / x) * x                            # first multiple of x after Y0
    probe = nxt - L                                      # predicted up-crossing position
    ok_lo = indicators(0, x, 1)                          # placeholder
    eps = 1e-6 * x
    i1, _, _, _ = indicators(Y0, x, wmax)
    lo = np.array([1 if (((p - e) / xx) % 1.0) >= aa else 0
                   for p, e, xx, aa in zip(probe, eps, x, a0)], np.int8)
    hi = np.array([1 if (((p + e) / xx) % 1.0) >= aa else 0
                   for p, e, xx, aa in zip(probe, eps, x, a0)], np.int8)
    inwin = (probe > Y0) & (nxt <= Y0 + H)               # pair fully inside the window
    frac_pairs_in = float(inwin.sum()) / max(1, int(dv.sum()))
    return dict(
        Y0=Y0, X=X, H=H, grid=grid, wmax=wmax, Y13=Y0 ** (1 / 3.0),
        wraps=int(wr.sum()), divisors=int(dv.sum()), per_x_wraps_eq_div=bool(np.array_equal(wr, dv)),
        up=int(up.sum()), dn=int(dn.sum()), up_minus_dn=int(up.sum() - dn.sum()),
        per_x_up_eq_dn=int((up == dn).sum()), n_x=len(x),
        L_mean=float(L.mean()), L_over_Y13=float(L.mean() / Y0 ** (1 / 3.0)), CP=CP,
        L_min=float(L.min()), L_max=float(L.max()), L_median=float(np.median(L)),
        probe_lo_is_off=int((lo == 0).sum()), probe_hi_is_on=int((hi == 1).sum()),
        pairs_in_window=int(inwin.sum()), frac_pairs_in_window=frac_pairs_in,
        a_motion_max=float(np.abs(aH - a0).max()), a_motion_mean=float(np.abs(aH - a0).mean()),
        mean_1_minus_a=float((1 - a0).mean()),
        a_motion_ratio=float(np.abs(aH - a0).max() / (1 - a0).mean()),
        pred_a_ratio=float(H / (0.605 * Y0 ** (1 / 3.0))),
        net_V=int(indH.sum() - ind0.sum()),
    )

if __name__ == "__main__":
    out = []
    for Y0, X, G in [(10**8, 5000, 3000), (10**8, 3600, 3000), (10**9, 15811, 1200)]:
        Y13 = Y0 ** (1 / 3.0)
        o = run(Y0, X, 0.346 * Y13, G)
        out.append(o); print(json.dumps(o, indent=1))
    # P2: fraction of pairs inside the window as H grows (cheap: endpoints only)
    Y0, X = 10**8, 5000
    x = np.arange(X + 1, 2 * X + 1, dtype=np.float64)
    wmax = int(math.ceil(3 * K0C * (Y0 / (2.0 * X) ** 3) ** (-1 / 3.0)))
    _, a0, _, _ = indicators(Y0, x, wmax)
    L = (1 - a0) * x; nxt = np.ceil(Y0 / x) * x
    tab = {}
    for f in (0.346, 0.5, 0.6925, 0.874, 1.4, 2.0, 4.0):
        H = f * Y0 ** (1 / 3.0)
        ndiv = sum(math.floor((Y0 + H) / xi) - math.floor(Y0 / xi) for xi in range(X + 1, 2 * X + 1))
        inw = int((((nxt - L) > Y0) & (nxt <= Y0 + H)).sum())
        tab[str(f)] = dict(H=H, pairs_in=inw, divisors=ndiv,
                           frac=inw / max(1, ndiv), frac_Lx_le_H=float((L <= H).mean()))
    print(json.dumps(tab, indent=1))
    json.dump(dict(runs=out, pairs_table=tab), open("pairing.json", "w"), indent=1)
