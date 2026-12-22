"""Round 200: the frozen predictions (no prime data).  For q in QS, pairs (a, b) of units, grid x_k = 10^(6 + k/8),
k = 0..32: the predicted count increments over [1e6, x] for
  (i)   LOS: li(x)/phi^2 (1 + c_1 lnln x/ln x + c_2/ln x), c_2 by LOS (2.23) (= ours, r200_lib identity check);
  (i0)  LOS with c_2 = 0 (diagnostic);
  (ii)  pair-truncated heuristic (LOS (2.9)-(2.15)) evaluated exactly at finite y: (1/q) int rho^2 alpha^{n_h} (1 + L) dy;
  (ii') its Gaussian completion: interior pair term exponentiated, endpoint terms linear (reported, no rule);
  (iii) control: int Z_{b-a}(q; ln y) / ln^2 y dy with the plain singular series.
Fractions p_ab = P_ab / sum_b P_ab are what the test compares.  Output: r200_pred.json."""
import json, math
import numpy as np
import mpmath as mp
from sympy import totient
from r200_lib import c1_los, c2_los_closed, units, PairModel, control_densities

QS = (3, 4, 5, 8, 10)
X0 = 1e6
GRID = [10 ** (6 + k / 8) for k in range(33)]
HMAX = 2500          # alpha^{n_h} < e^{-2500/26} = 1e-42 at x = 1e10
DU = 0.005           # Simpson step in u = ln y

def li(x):
    return float(mp.li(x))

def main():
    out = {'QS': QS, 'X0': X0, 'GRID': GRID, 'HMAX': HMAX, 'DU': DU, 'c1': {}, 'c2': {}, 'pred': {}}
    u = np.arange(math.log(X0), math.log(GRID[-1]) + DU / 2, DU)
    u = u[:len(u) - (1 - len(u) % 2)]          # odd number of nodes for Simpson
    w = np.ones(len(u)); w[1:-1:2] = 4; w[2:-1:2] = 2; w *= DU / 3
    y = np.exp(u)
    for q in QS:
        phi = int(totient(q)); U = units(q)
        pm = PairModel(q, HMAX)
        d_lin = pm.densities(u, False); d_exp = pm.densities(u, True)
        d_ctl = control_densities(q, u, HMAX)
        c1 = {f"{a},{b}": float(c1_los(q, a, b)) for a in U for b in U}
        c2 = {f"{a},{b}": float(c2_los_closed(q, a, b)) for a in U for b in U}
        out['c1'][q] = c1; out['c2'][q] = c2
        pred = {m: {} for m in ('i', 'i0', 'ii', 'iip', 'iii')}
        for a in U:
            for b in U:
                k = f"{a},{b}"
                rows = {m: [] for m in pred}
                for x in GRID:
                    L1 = math.log(x); L10 = math.log(X0)
                    los = lambda xx, LL, cc2: li(xx) / phi ** 2 * (1 + c1[k] * math.log(LL) / LL + cc2 / LL)
                    rows['i'].append(los(x, L1, c2[k]) - los(X0, L10, c2[k]))
                    rows['i0'].append(los(x, L1, 0.0) - los(X0, L10, 0.0))
                    sel = u <= math.log(x) + 1e-12
                    ww = w.copy(); ww[~sel] = 0
                    # integrand in u: dens(y) * y (dy = y du); the (1/q) prefactor is common to all pairs
                    rows['ii'].append(float(np.sum(ww * d_lin[(a, b)] * y)) / q)
                    rows['iip'].append(float(np.sum(ww * d_exp[(a, b)] * y)) / q)
                    rows['iii'].append(float(np.sum(ww * d_ctl[(a, b)] * y)))
                for m in pred: pred[m][k] = rows[m]
        out['pred'][q] = pred
        # fractions at 1e10 for the registration
        print(f"q = {q}: fractions at x = 1e10  (pair: i / ii / ii' / iii)")
        for a in U:
            tot = {m: sum(pred[m][f"{a},{b}"][-1] for b in U) for m in pred}
            for b in U:
                k = f"{a},{b}"
                print("  (%d,%d) c1 %+.3f c2 %+.5f   %.6f / %.6f / %.6f / %.6f" % (a, b, c1[k], c2[k], *(pred[m][k][-1] / tot[m] for m in ('i', 'ii', 'iip', 'iii'))))
    json.dump(out, open('r200_pred.json', 'w'))

if __name__ == '__main__':
    main()
