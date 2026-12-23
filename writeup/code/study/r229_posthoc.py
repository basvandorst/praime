#!/usr/bin/env python3
"""Round 229, post-hoc analysis (NOT registered; r229.py is left as registered).

  (a) control: the swap comb mirrored (Z replaced by its conjugate, i.e. masses at u_H + ln q instead of u_H - ln q)
      on round 225's 80 cells and on the 162 fresh cells
  (b) fresh cells by curve and by cut (marginal chi-squares and amplitudes of the correction)
  (c) the measured corner function on the fresh tails: D = -(q - lag) pi T/(2 (y+1)) at delta = 0.1, pooled in bins of
      s over curves and cuts, against D0 and the derived D
  (d) amplitude of the correction on the fresh cells with the cut 250 left out, and pooled with round 225's cells
Usage: r229_posthoc.py <scratch dir>     (needs r229_ztab.npz and zeros_11a.npy, zeros_37a.npy in the scratch dir)
"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r229 as A
R, Q, H, U0, PI = A.R, A.Q, A.H, A.U0, math.pi


def main(scr):
    OUT = A.OUT
    pred = json.load(open(os.path.join(OUT, 'r229_predictions.json'))); bl = json.load(open(os.path.join(OUT, 'r229_blind.json')))
    p225 = json.load(open(os.path.join(OUT, 'r225_predictions.json'))); b225 = json.load(open(os.path.join(OUT, 'r225_blind.json')))
    zt = np.load(os.path.join(scr, 'r229_ztab.npz')); r = zt['r']; out = {}
    # ---- (a) mirrored control, known cells
    blks = Q.blocks(p225, ['11a', '37a'], 'main'); ks = p225['kshift'][:4]; vg = np.arange(-5.0, 8.5, 0.004); psis = {}
    zero = np.zeros(R.J + 2); mu0, mu1, mum, Si, qv = [], [], [], [], []
    rows = {(x['object'], x['band'], x['window']): x for x in pred['known']['rows']}
    for (name, bname, wi), mu, cov, M in blks:
        w = p225['windows'][wi]; info = p225['objects'][name]['bands'][bname]; Zm = np.conj(zt['Zreg_' + name]); sw = np.zeros(4)
        for i, k in enumerate(ks):
            if bname == 'tail':
                sw[i] = A.corr_tail(name, info['Ta'], r, Zm, zero, w['j0'], w['j1'], k)[0]
            else:
                key = (name, round(w['Lw'], 6))
                if key not in psis:
                    psis[key] = A.psi_table(r, Zm, w['Lw'], vg)
                g = Q.get_zeros(scr, name); g = g[(g > info['Ta']) & (g <= info['Tb'])]
                sw[i] = A.corr_band(name, g, (bname, info['Ta'], info['Tb']), vg, psis[key], zero, w['j0'], w['j1'], k)[0]
        row = rows[(name, bname, wi)]
        mu0.append(mu['B']); mu1.append(np.array(row['H1'])); mum.append(mu['B'] + sw + np.array(row['prime'])); Si.append(cov['iB'])
        qv.append(np.array(b225['q'][name][bname][wi][:4]))
    k1 = A.stats(mu0, mu1, Si, qv); km = A.stats(mu0, mum, Si, qv)
    out['known'] = dict(H1=k1, mirrored=km)
    print(f'(a) known cells (80): chi2 H0 {k1["chi2_H0"]:.1f}, H1 {k1["chi2_H1"]:.1f}, mirrored comb {km["chi2_H1"]:.1f}; '
          f'amplitude H1 {k1["amp_corr"]:+.3f} +- {k1["amp_corr_se"]:.3f}, mirrored {km["amp_corr"]:+.3f} +- {km["amp_corr_se"]:.3f}')
    # ---- fresh cells
    dl = pred['deltas']; kf = pred['kshift']; nd = len(dl); nc = len(A.CUTSF)
    f0, f1, fm, fS, fq, lab = [], [], [], [], [], []
    for name in A.FRESH:
        Zm = np.conj(zt['Zreg_' + name])
        for ci, cell in enumerate(pred['fresh'][name]['cells']):
            lag = np.array(bl['lag'][name][ci]); sw = np.zeros((nc, nd))
            for a, T in enumerate(A.CUTSF):
                for i, k in enumerate(kf):
                    sw[a, i] = A.corr_tail(name, T, r, Zm, np.zeros(A.JF + 2), cell['j0'], cell['j1'], k)[0]
            f0.append((np.array(cell['mu_H0']) + lag).ravel()); f1.append((np.array(cell['mu_H1']) + lag).ravel())
            fm.append((np.array(cell['mu_H0']) + sw + np.array(cell['prime']) + lag).ravel())
            fS.append(np.linalg.inv(np.array(cell['cov']))); fq.append(np.array(bl['q'][name][ci]).ravel()); lab.append((name, ci))
    s1 = A.stats(f0, f1, fS, fq); sm = A.stats(f0, fm, fS, fq)
    out['fresh'] = dict(H1=s1, mirrored=sm)
    print(f'(a) fresh cells (162): chi2 H0 {s1["chi2_H0"]:.1f}, H1 {s1["chi2_H1"]:.1f}, mirrored comb {sm["chi2_H1"]:.1f}; '
          f'amplitude H1 {s1["amp_corr"]:+.3f} +- {s1["amp_corr_se"]:.3f}, mirrored {sm["amp_corr"]:+.3f} +- {sm["amp_corr_se"]:.3f}')
    # ---- (b) by curve, by cut (marginal blocks of one cut)
    out['by_curve'] = {}; out['by_cut'] = {}
    for name in A.FRESH:
        sel = [i for i, l in enumerate(lab) if l[0] == name]
        st = A.stats([f0[i] for i in sel], [f1[i] for i in sel], [fS[i] for i in sel], [fq[i] for i in sel]); out['by_curve'][name] = st
        print(f'(b) {name}: chi2 H0 {st["chi2_H0"]:.1f}, H1 {st["chi2_H1"]:.1f} on {len(sel) * nc * nd}; amplitude {st["amp_corr"]:+.3f} +- {st["amp_corr_se"]:.3f}; '
              f'of H1 {st["amp_H1"]:.3f} +- {st["amp_H1_se"]:.3f}')
    for a, T in enumerate(A.CUTSF):
        ix = list(range(a * nd, (a + 1) * nd)); covs = [np.linalg.inv(np.linalg.inv(S)[np.ix_(ix, ix)]) for S in fS]
        st = A.stats([v[ix] for v in f0], [v[ix] for v in f1], covs, [v[ix] for v in fq]); out['by_cut'][str(T)] = st
        print(f'(b) cut {T:g} alone: chi2 H0 {st["chi2_H0"]:.1f}, H1 {st["chi2_H1"]:.1f} on {len(fS) * nd}; amplitude {st["amp_corr"]:+.3f} +- {st["amp_corr_se"]:.3f}')
    # ---- (d) without the cut 250; pooled with round 225
    ix = list(range(nd, nc * nd)); covs = [np.linalg.inv(np.linalg.inv(S)[np.ix_(ix, ix)]) for S in fS]
    st = A.stats([v[ix] for v in f0], [v[ix] for v in f1], covs, [v[ix] for v in fq]); out['without_250'] = st
    print(f'(d) fresh without the cut 250 (108 cells): chi2 H0 {st["chi2_H0"]:.1f}, H1 {st["chi2_H1"]:.1f}; amplitude {st["amp_corr"]:+.3f} +- {st["amp_corr_se"]:.3f}')
    w1, w2 = k1['d2'], s1['d2']; pooled = (w1 * k1['amp_corr'] + w2 * s1['amp_corr']) / (w1 + w2)
    out['pooled_amp'] = dict(value=pooled, se=1 / math.sqrt(w1 + w2))
    print(f'(d) amplitude of the correction pooled over round 225 (known) and the fresh cells: {pooled:+.3f} +- {1 / math.sqrt(w1 + w2):.3f}')
    # ---- (c) measured D(s) on the fresh tails, delta = 0.1
    Dr = []
    for (name, ci), a0, a1, S, q in zip(lab, f0, f1, fS, fq):
        cell = pred['fresh'][name]['cells'][ci]; C = np.linalg.inv(S); y = 1 + dl[0]
        lag = np.array(bl['lag'][name][ci])
        for a, T in enumerate(A.CUTSF):
            fac = PI * T / (2 * (y + 1)); i = a * nd
            sm_ = float(Q.ell(name, T)) - (U0 + H * (cell['j0'] + cell['j1'] - 1) / 2 + math.log(y) * y / (y + 1)) / 2
            Dr.append(dict(curve=name, T=T, s=sm_, D=-(q[i] - lag[a, 0]) * fac, D0=-(a0[i] - lag[a, 0]) * fac, D1=-(a1[i] - lag[a, 0]) * fac,
                           sd=math.sqrt(C[i, i]) * fac))
    out['D_cells'] = Dr; out['D_bins'] = []
    print('(c) D(s) from the fresh tails (delta = 0.1; 54 cells; cuts nested, errors a guide): s-bin, cells, measured, D0, derived, se')
    for lo, hi in ((1.0, 2.1), (0.5, 1.0), (0.0, 0.5), (-0.5, 0.0), (-1.0, -0.5), (-1.5, -1.0), (-2.2, -1.5), (-3.4, -2.2)):
        rs = [x for x in Dr if lo <= x['s'] < hi]
        if not rs:
            continue
        w = np.array([1 / x['sd'] ** 2 for x in rs]); f = lambda key: float(np.sum(w * np.array([x[key] for x in rs])) / np.sum(w))
        out['D_bins'].append(dict(lo=lo, hi=hi, n=len(rs), D=f('D'), D0=f('D0'), D1=f('D1'), se=float(1 / math.sqrt(np.sum(w)))))
        print(f'   [{lo:+.1f}, {hi:+.1f}): {len(rs):2d}  {f("D"):+.3f}  {f("D0"):+.3f}  {f("D1"):+.3f}  {out["D_bins"][-1]["se"]:.3f}')
    json.dump(out, open(os.path.join(OUT, 'r229_posthoc.json'), 'w'), indent=0)
    print('RESULT posthoc: PASS (no rule; report only)')
    return True


if __name__ == '__main__':
    if len(sys.argv) != 2 or not os.path.isdir(sys.argv[1]):
        print('usage: r229_posthoc.py <scratch dir>'); sys.exit(2)
    if not all(os.path.exists(os.path.join(sys.argv[1], f)) for f in ('r229_ztab.npz', 'zeros_11a.npy', 'zeros_37a.npy')):
        print('the scratch dir must hold r229_ztab.npz, zeros_11a.npy, zeros_37a.npy'); sys.exit(2)
    sys.exit(0 if main(sys.argv[1]) else 1)
