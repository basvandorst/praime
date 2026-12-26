#!/usr/bin/env python3
"""h226: test the derived laws for N_bulk, N_frag, ell_frag against the measured populations.

Derived (NOTE.md):
  N_bulk = int_X^2X 2 gamma_x * #F(k_1(x)) dx          (no free constant)
  N_frag = c * int_X^2X 2 gamma_x * gamma_x^(-1/3) * sum_{k<=k_1} phi(k)/k dx
  ell_frag = c_l * gamma^(-1/3)  with c_l = rho * 1.1447, rho = ell/k capped below 1
with k_1(x) = 0.44 gamma_x^(-1/6), gamma_x = Y/x^3.
"""
import json, math, glob
import numpy as np
from sympy import totient

PHI = [0] + [int(totient(k)) for k in range(1, 200)]


def block_integrals(Yc, X, m=200001):
    x = np.linspace(X + 1, 2 * X, m)
    g = Yc / x ** 3
    k1 = 0.44 * g ** (-1 / 6)
    w = 2 * g                      # d beta'/dx, sweep density
    FK = np.zeros_like(x)          # #F(k_1) = sum_{k<=k1} phi(k)
    S1 = np.zeros_like(x)          # sum_{k<=k1} phi(k)/k
    for k in range(1, 200):
        msk = k1 >= k
        if not msk.any():
            break
        FK[msk] += PHI[k]
        S1[msk] += PHI[k] / k
    sweeps = np.trapezoid(w, x)
    Nb = np.trapezoid(w * FK, x)
    Nf = np.trapezoid(w * g ** (-1 / 3) * S1, x)
    return sweeps, Nb, Nf


def fit(xs, ys):
    """slope of log10 y on log10 x with a jackknife error."""
    lx, ly = np.log10(xs), np.log10(ys)
    s = np.polyfit(lx, ly, 1)[0]
    js = [np.polyfit(np.delete(lx, i), np.delete(ly, i), 1)[0] for i in range(len(lx))]
    n = len(js)
    return s, math.sqrt((n - 1) / n * np.sum((np.array(js) - np.mean(js)) ** 2))


rows = []
for f in sorted(glob.glob('f1e*.json'), key=lambda s: float(s[1:-5])):
    rows.append(json.load(open(f)))

print(f"{'Y':>7} {'K0':>6} {'swp':>5} {'Nb':>7} {'3#F':>7} {'rat':>5} {'Nf':>8} {'pred':>8} {'c':>6} "
      f"{'Lf':>7} {'Lf/g13':>7} {'rho':>6} {'Kf/K0':>6}")
tab = {}
for r in rows:
    Yc, X = r['Yc'], int(r['X'])
    sw, Nbp, Nfp = block_integrals(Yc, X)
    rho = r['Lf'] / r['Kf']
    print(f"{Yc:7.0e} {r['K0']:6.2f} {sw:5.2f} {r['Nb']:7.2f} {Nbp:7.2f} {r['Nb']/Nbp:5.3f} "
          f"{r['Nf']:8.1f} {Nfp:8.1f} {r['Nf']/Nfp:6.4f} {r['Lf']:7.2f} {r['Lf']/r['g13']:7.4f} "
          f"{rho:6.4f} {r['Kf']/r['K0']:6.4f}")
    tab[Yc] = dict(r, sweeps=sw, Nbp=Nbp, Nfp=Nfp, rho=rho)

Y = np.array([r['Yc'] for r in rows])
print("\nexponents in Y (log-log slope, jackknife error):")
for key, lab, derived in (('Nf', 'N_frag', 0.25), ('Lf', 'ell_frag', 1 / 6), ('Nb', 'N_bulk', 1 / 6),
                          ('Lb', 'ell_bulk', 1 / 3), ('Kf', 'kbar_frag', 1 / 6),
                          ('fshare', 'frag share', 0.0), ('bshare', 'bulk share', -1 / 12),
                          ('tshare', 'total share', 0.0)):
    v = np.array([r[key] for r in rows])
    s, e = fit(Y, v)
    s3, _ = fit(Y[-3:], v[-3:])
    s2 = math.log10(v[-1] / v[-2]) / math.log10(Y[-1] / Y[-2])
    print(f"  {lab:>11}: all {s:+.4f} +- {e:.4f}   top3 {s3:+.4f}   last step {s2:+.4f}   derived {derived:+.4f}")

print("\nnormalised ratios (flat <=> derived exponent right):")
for key, nrm, lab in (('Nf', 'g12', 'N_frag/gamma^-1/2'), ('Lf', 'g13', 'ell_frag/gamma^-1/3'),
                      ('Nb', 'g13', 'N_bulk/gamma^-1/3')):
    v = np.array([r[key] / r[nrm] for r in rows])
    s, e = fit(Y, v)
    print(f"  {lab:>20}: " + " ".join(f"{x:.4f}" for x in v) + f"   slope {s:+.4f} +- {e:.4f}")
for lab, v in (('N_frag/pred', np.array([tab[y]['Nf'] / tab[y]['Nfp'] for y in sorted(tab)])),
               ('N_bulk/pred', np.array([tab[y]['Nb'] / tab[y]['Nbp'] for y in sorted(tab)])),
               ('rho=ell/k', np.array([tab[y]['rho'] for y in sorted(tab)]))):
    s, e = fit(Y, v)
    print(f"  {lab:>20}: " + " ".join(f"{x:.4f}" for x in v) + f"   slope {s:+.4f} +- {e:.4f}")

json.dump({str(int(k)): {kk: vv for kk, vv in v.items() if not isinstance(vv, str)}
           for k, v in tab.items()}, open('analyse.json', 'w'), indent=1)

# theta = fraction of the transition layer's columns that are narrow islands (must be <= 1)
print("\ntheta = N_frag*ell_frag / (layer columns), layer = 3 * sum_k phi(k) * (gamma^(1/3)/k)/(2 gamma):")
th = []
for r in rows:
    Yc, X = r['Yc'], int(r['X'])
    x = np.linspace(X + 1, 2 * X, 200001)
    g = Yc / x ** 3
    k1 = 0.44 * g ** (-1 / 6)
    S1 = np.zeros_like(x)
    for k in range(1, 200):
        msk = k1 >= k
        if not msk.any():
            break
        S1[msk] += PHI[k] / k
    # layer column width: for each k-cell crossed, the layer is ~ gamma^(1/3)/k wide in beta',
    # i.e. gamma^(1/3)/(2 gamma k) columns, crossed 2 gamma dx times per dx -> integrate
    layer = np.trapezoid(2 * g * (g ** (1 / 3) / (2 * g)) * S1, x)
    th.append(r['Nf'] * r['Lf'] / layer)
th = np.array(th)
s, e = fit(Y, th)
print("  " + " ".join(f"{t:.4f}" for t in th) + f"   slope {s:+.4f} +- {e:.4f}")
print(f"  bounded by 1: max {th.max():.4f};  increments " + " ".join(f"{d:+.4f}" for d in np.diff(th)))
