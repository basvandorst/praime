"""h214 P1/P2/P6: the orbit piece -- identity, wraps, step sizes, discrepancies."""
import numpy as np, json, sys
import jet

def star_disc(u):
    """star discrepancy of u in [0,1) (sorted gap form)"""
    v = np.sort(np.mod(u, 1.0)); n = v.size
    i = np.arange(1, n + 1)
    return float(max(np.max(i / n - v), np.max(v - (i - 1) / n)))

out = {}
for Y in (10**8, 10**10):
    x = jet.octave(Y)
    al, bp, g, rx, r2, x, x2 = jet.jet(Y, x)
    # P1: integer identity
    lhs = rx                      # Y mod x
    rhs = r2 % x                  # (Y mod x^2) mod x
    ident_int = bool(np.array_equal(lhs, rhs))
    ident_float = float(np.abs(al - np.mod(x * bp, 1.0)).max())
    # P2: wraps of beta' and step sizes
    d = np.diff(bp)
    wraps = int((d > 0.5).sum())          # upward jumps = downward wraps
    steps = -d[d < 0.5]                   # genuine decrements
    g_mid = g[:-1][d < 0.5]
    y = g ** (1.0 / 3.0)
    D_bp = star_disc(bp)
    D_al = star_disc(al)
    # P6: columns per resolution cell (s-interval of length y), and w-discrepancy inside one cell
    y_top = float(y[-1]); y_foot = float(y[0])
    # cells in s of length y_mid around the block middle
    mid = len(x) // 2
    y_mid = float(y[mid]); g_mid0 = float(g[mid])
    per_cell = y_mid / (2 * g_mid0)
    # take the columns whose beta' lies within y_mid of beta'[mid]
    sel = np.abs(np.mod(bp - bp[mid] + 0.5, 1.0) - 0.5) <= y_mid / 2
    w = (1.0 - al[sel]) / y[sel]          # rescaled fine coordinate in [0, 1/y]
    wmax = float(np.max(w)) if w.size else 0.0
    D_w = star_disc(w / wmax) if w.size > 2 else None
    out[str(Y)] = dict(
        n=len(x), x0=int(x[0]), x1=int(x[-1]),
        ident_int=ident_int, ident_float=ident_float,
        wraps=wraps, step_min=float(steps.min()), step_max=float(steps.max()),
        step_ratio=float(steps.max() / steps.min()),
        step_over_2gamma=float(np.median(steps / (2 * g_mid))),
        y_foot=y_foot, y_top=y_top, K0_foot=float(1.1447 / y_foot), K0_top=float(1.1447 / y_top),
        D_betaprime=D_bp, D_alpha=D_al,
        per_cell_pred=float(Y ** (1 / 3) / 2), per_cell=float(per_cell),
        n_in_cell=int(sel.sum()), D_w_in_cell=D_w, w_range=wmax)
    print(Y, json.dumps(out[str(Y)], indent=1))
json.dump(out, open('orbit.json', 'w'), indent=1)
