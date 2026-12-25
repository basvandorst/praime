"""Dynamics of the hull vertex sequence: last-point rule, Farey determinants, conditional means of the residual map.
Usage: stats3.py x0"""
import sys, json
import numpy as np, gmpy2

def main(x0):
    d = np.load(f"verts_{x0}.npz"); a, b, r, dx, dy, g = (d[k] for k in ("a", "b", "r", "dx", "dy", "g"))
    p = int(gmpy2.next_prime(x0)); p13 = p ** (1 / 3)
    dxp, dyp = dx // g, dy // g
    C = b[:-1] * dxp - a[:-1] * dyp            # cross term; residual along the edge r_j = r_v + j C - j^2 dxp dyp
    # last-point rule: the point after the far vertex on the same lattice line is on or below the curve (r_{g+1} <= 0)
    r_next = r[:-1] + (g + 1) * C - (g + 1) ** 2 * dxp * dyp
    last_rule = float((r_next <= 0).mean())
    # Farey determinant between consecutive primitive directions
    det = dxp[:-1] * dyp[1:] - dyp[:-1] * dxp[1:]
    vals, cnts = np.unique(det, return_counts=True)
    top = sorted(zip(cnts.tolist(), vals.tolist()), reverse=True)[:6]
    # conditional mean of next residual given current (interior vertices), 5 quantile bins
    rn = r / p13; cur, nxt = rn[1:-2], rn[2:-1]
    qs = np.quantile(cur, [0, .2, .4, .6, .8, 1.0]); cm = []
    for i in range(5):
        m = (cur >= qs[i]) & (cur <= qs[i + 1]); cm.append(round(float(nxt[m].mean()), 3))
    # linearised expansion factor: d r_{v+1} / d r_v along the parabola root = S * (2 dxp dyp / C^2)-type: measure S/C and 2 dxp dyp r / C^2
    S = np.sqrt(C.astype(float) ** 2 + 4 * dxp * dyp * (r[:-1] - 1.0))
    lam = S * 2 * dxp * dyp / C.astype(float) ** 2 * p13      # sensitivity of {j*} S to r_v in units p^(1/3)
    # scales
    out = dict(x0=x0, edges=len(dx), last_point_rule_frac=round(last_rule, 4),
               farey_det_top=[(int(v), int(c)) for c, v in top], frac_det1=round(float((det == 1).mean()), 4),
               C_over_p13=dict(mean=round(float(C.mean()) / p13, 3), q10=round(float(np.quantile(C, .1)) / p13, 3), q90=round(float(np.quantile(C, .9)) / p13, 3)),
               dxdy_over_p13=dict(mean=round(float((dxp * dyp).mean()) / p13, 3)),
               g_mean=round(float(g.mean()), 3), g_hist=np.bincount(np.minimum(g, 12)).tolist(),
               cond_mean_next_by_cur_quintile=cm, cur_quintile_edges=[round(float(q), 3) for q in qs],
               sensitivity_lambda=dict(mean=round(float(lam.mean()), 3), median=round(float(np.median(lam)), 3)))
    return out

if __name__ == "__main__":
    print(json.dumps(main(int(float(sys.argv[1])))))
