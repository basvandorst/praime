"""h245 / C7 repaired. Two defects in the first attempt:
 (1) threshold 2/M exceeds 1/2 for M <= 4, so every point counted as exceptional and the
     test was vacuous; now M >= 5 and eps = min(2/M, 1/2) is reported;
 (2) the first M that works is an accident of sign (section 286's M_first vs M_stable);
     now STABLE: holds for every M' in [M, Mcap].
Reports the honest cost M + n_corr(M), i.e. harmonics plus corrected points.
"""
import json, sys
import numpy as np
from mine import piece

PI = np.pi


def analyse(Y, x0, cfac=2.0):
    p = piece(Y, x0)
    l, D, dist, r = p["l"], p["D"], p["dist"], p["r"]
    u = np.array([ri / float(D) for ri in r])
    psi = u - 0.5
    Psi = float(psi.sum())
    dd = np.array([d / float(D) for d in dist])
    Mcap = max(12, int(6 * np.sqrt(l)))
    tw = 2.0 * PI * u
    acc = np.zeros(l)
    plain_ok, corr_ok, ncorr = [], [], []
    for M in range(1, Mcap + 1):
        acc -= np.sin(M * tw) / (PI * M)
        plain_ok.append(abs(acc.sum() - Psi) < 0.5)
        if M >= 5:
            exc = dd < min(cfac / M, 0.5)
            c = acc.sum() - acc[exc].sum() + psi[exc].sum()
            corr_ok.append(abs(c - Psi) < 0.5)
            ncorr.append(int(exc.sum()))
        else:
            corr_ok.append(False)
            ncorr.append(l)

    def stable(flags, lo=0):
        s = None
        for i in range(len(flags) - 1, lo - 1, -1):
            if flags[i]:
                s = i + 1
            else:
                break
        return s

    Mp = stable(plain_ok)
    Mc = stable(corr_ok, lo=4)
    cost = (Mc + ncorr[Mc - 1]) if Mc else None
    return dict(Y=Y, x0=x0, l=l, Mcap=Mcap, M_plain=Mp, M_corr=Mc,
                n_corr=(ncorr[Mc - 1] if Mc else None), cost=cost,
                sqrtl=float(np.sqrt(l)), n_int=p["n_int"])


if __name__ == "__main__":
    scales = [(10 ** 8, [2200, 3000, 4000, 5500, 7500]),
              (10 ** 10, [12000, 17000, 24000, 33000, 55000]),
              (10 ** 12, [120000, 170000, 240000, 330000])]
    rows = []
    for Y, xs in scales:
        for x0 in xs:
            row = analyse(Y, x0)
            rows.append(row)
            print("Y=%.0e l=%5d  M_plain=%s  M_corr=%s  n_corr=%s  cost=%s  2sqrt(2l)=%.0f"
                  % (Y, row["l"], row["M_plain"], row["M_corr"], row["n_corr"],
                     row["cost"], 2 * np.sqrt(2 * row["l"])), flush=True)
    json.dump(rows, open("corr2.json", "w"))
