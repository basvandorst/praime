"""h245 / C7 final form: minimise the HONEST cost M + n_corr(M) over the region where
corrected recovery is stable. (corr2 showed the least stable M is degenerate: at M = 5
the window 2/M = 0.4 corrects 80 % of the points, which 'works' but costs ~l.)
"""
import json
import numpy as np
from mine import piece

PI = np.pi


def curve(Y, x0, cfac=2.0):
    p = piece(Y, x0)
    l, D, dist, r = p["l"], p["D"], p["dist"], p["r"]
    u = np.array([ri / float(D) for ri in r])
    psi = u - 0.5
    Psi = float(psi.sum())
    dd = np.array([d / float(D) for d in dist])
    Mcap = max(12, int(6 * np.sqrt(l)))
    tw = 2.0 * PI * u
    acc = np.zeros(l)
    ok, ncorr = [], []
    for M in range(1, Mcap + 1):
        acc -= np.sin(M * tw) / (PI * M)
        exc = dd < min(cfac / M, 0.5)
        c = acc.sum() - acc[exc].sum() + psi[exc].sum()
        ok.append(bool(abs(c - Psi) < 0.5))
        ncorr.append(int(exc.sum()))
    # stable region: largest suffix of all-True
    start = Mcap
    for i in range(Mcap - 1, -1, -1):
        if ok[i]:
            start = i + 1
        else:
            break
    costs = [(M + ncorr[M - 1], M, ncorr[M - 1]) for M in range(start, Mcap + 1)]
    best = min(costs) if costs else (None, None, None)
    return dict(Y=Y, x0=x0, l=l, stable_from=start, cost=best[0], M=best[1],
                n_corr=best[2], sqrtl=float(np.sqrt(l)), Mcap=Mcap)


if __name__ == "__main__":
    scales = [(10 ** 8, [2200, 3000, 4000, 5500, 7500]),
              (10 ** 10, [12000, 17000, 24000, 33000, 55000]),
              (10 ** 12, [120000, 170000, 240000, 330000])]
    rows = []
    for Y, xs in scales:
        for x0 in xs:
            row = curve(Y, x0)
            rows.append(row)
            print("Y=%.0e l=%5d stable_from=%3d  best cost=%4s at M=%4s (n_corr=%4s)  "
                  "cost/sqrt(l)=%.2f" % (Y, row["l"], row["stable_from"], row["cost"],
                                         row["M"], row["n_corr"],
                                         row["cost"] / row["sqrtl"]), flush=True)
    json.dump(rows, open("corr3.json", "w"))
