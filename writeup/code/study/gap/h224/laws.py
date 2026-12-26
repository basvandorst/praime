#!/usr/bin/env python3
"""h224 item 3/4: for each of the two terms, is it a power of Y or a logarithm of K_0?

Six scales 1e7-1e12 (1e7-1e11 from h221's data via split.json, 1e12 from this fork's own
implementation, which reproduces 1e10 to 0.4 %).  For each term fit
    (a) c * Y^e          (b) c * lnK_0^m   (m = +1 or -1 fixed)   (c) c * K_0^0.3
and report the residual spread of each.

Usage: laws.py split.json h1e12.json out.json
"""
import sys, json, math
import numpy as np


def fitstats(x, y, name):
    """y ~ c * x : report the spread of y/x about its mean (per cent)"""
    r = y / x
    return dict(law=name, mean=float(r.mean()), spread_pct=float(100 * r.std() / r.mean()),
                ratios=[float(v) for v in r])


def main():
    sp = json.load(open(sys.argv[1]))
    h12 = json.load(open(sys.argv[2]))
    Y = np.array([r['Y'] for r in sp['rows']] + [h12['Y']])
    K0 = np.array([r['K0'] for r in sp['rows']] + [h12['K0']])
    frag = np.array([r['frag'][0] for r in sp['rows']] + [h12['frag'][0]])
    bulk = np.array([r['bulk'][0] for r in sp['rows']] + [h12['bulk'][0]])
    tot = np.array([r['tot'][0] for r in sp['rows']] + [h12['tot'][0]])
    lnK = np.log(K0)
    out = {'Y': [float(v) for v in Y], 'K0': [float(v) for v in K0],
           'frag': [float(v) for v in frag], 'bulk': [float(v) for v in bulk],
           'tot': [float(v) for v in tot]}

    print("   Y      K0    lnK0    frag     bulk      tot    frag/bulk")
    for i in range(len(Y)):
        print(f"{Y[i]:7.0e} {K0[i]:6.2f} {lnK[i]:6.3f} {frag[i]:.5f} {bulk[i]:.5f} {tot[i]:.5f} "
              f"{frag[i]/bulk[i]:8.3f}")

    for nm, v in (('frag', frag), ('bulk', bulk), ('tot', tot)):
        e = float(np.polyfit(np.log(Y), np.log(v), 1)[0])
        cands = [fitstats(Y ** e, v, f'Y^{e:+.4f} (free)'),
                 fitstats(lnK, v, 'lnK0'),
                 fitstats(1.0 / lnK, v, '1/lnK0'),
                 fitstats(K0 ** 0.3, v, 'K0^0.3'),
                 fitstats(K0 ** -0.3, v, 'K0^-0.3'),
                 fitstats(np.ones_like(v), v, 'constant')]
        cands.sort(key=lambda c: c['spread_pct'])
        out[nm + '_exp'] = e
        out[nm + '_fits'] = cands
        print(f"\n{nm}: free power Y^{e:+.4f}; candidate laws by residual spread")
        for c in cands:
            print(f"    {c['law']:22s} spread {c['spread_pct']:6.2f} %")
    json.dump(out, open(sys.argv[3], 'w'), indent=1)


main()
