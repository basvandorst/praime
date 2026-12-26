#!/usr/bin/env python3
"""h220 analysis: the trivial bound over runs, and the between-band variance decomposition.

Detrend: every scale-free quantity is divided by Y^(1/3) (S, sqrt(Q)) or Y^(2/3) (S^2, Q) before
pooling, since the 20 % window moves mu by 6.3 %.

Usage: analyse.py b1e8.npz b1e10.npz b1e11.npz > summary.txt
"""
import sys, json, math
import numpy as np

K_NAMES = ['k<10', 'k10-19', 'k20-29', 'k30-49', 'k50+']
CP_LN2 = 0.4800343


def R_and_se(S2, Q):
    """R^2 = mean(S^2)/mean(Q); delta-method SE including both means' errors."""
    n = S2.size
    mS, mQ = S2.mean(), Q.mean()
    if mS <= 0 or mQ <= 0:
        return float('nan'), float('nan')
    vS = S2.var(ddof=1) / n
    vQ = Q.var(ddof=1) / n
    R = math.sqrt(mS / mQ)
    rel = 0.5 * math.sqrt(vS / mS ** 2 + vQ / mQ ** 2)
    return R, R * rel


def load(path):
    z = np.load(path)
    Yc, X, nY, K0, lnK0, spacing, L = z['meta']
    Y = z['Y']
    c13 = Y ** (1 / 3)
    d = dict(Yc=Yc, X=X, nY=int(nY), K0=K0, lnK0=lnK0, spacing=spacing, L=L,
             V=z['V'] / c13, P=z['P'] / c13, NR=z['NR'] / c13,
             Sg=z['Sg'] / c13, Qg=z['Qg'] / c13 ** 2, Ag=z['Ag'] / c13,
             Ar=z['Ar'] / c13, Qr=z['Qr'] / c13 ** 2,
             kbar=z['kbar'], ellbar=z['ellbar'], Vraw=z['V'])
    for tag in ('p', 'rf', 'rw'):
        d[tag + '_S'] = z[tag + '_S'] / c13[:, None]
        d[tag + '_Q'] = z[tag + '_Q'] / c13[:, None] ** 2
        d[tag + '_A'] = z[tag + '_A'] / c13[:, None]
        d[tag + '_C'] = z[tag + '_C']
    return d


def main():
    out = {}
    for path in sys.argv[1:]:
        d = load(path)
        tag = f"{d['Yc']:.0e}"
        r = {}
        mu = d['V'].mean()
        r['mu_over_Y13'] = round(float(mu), 6)
        r['mu_cpln2'] = CP_LN2
        r['lnK0'] = round(float(d['lnK0']), 4)
        r['nY'] = d['nY']
        r['spacing_over_L'] = round(float(d['spacing'] / d['L']), 1)
        r['passages_per_run'] = round(float((d['P'] / d['NR']).mean()), 2)

        # ---- item 1: trivial bound over passages vs runs
        Ap, Ar = d['Ag'].mean(), d['Ar'].mean()
        sAp = d['Ag'].std(ddof=1) / math.sqrt(d['nY'])
        sAr = d['Ar'].std(ddof=1) / math.sqrt(d['nY'])
        r['A_pass_over_mu'] = [round(float(Ap / mu), 5), round(float(sAp / mu), 5)]
        r['A_run_over_mu'] = [round(float(Ar / mu), 5), round(float(sAr / mu), 5)]
        r['ratio_pass_run'] = round(float(Ap / Ar), 4)
        r['A_pass_over_mu_lnK0'] = round(float(Ap / mu / d['lnK0']), 5)
        r['A_run_over_mu_lnK0'] = round(float(Ar / mu / d['lnK0']), 5)
        # how big is the run bound against the truth?
        rmsS = float(np.sqrt((d['Sg'] ** 2).mean()))
        r['rms_Sglobal_over_Y13'] = round(rmsS, 5)
        r['A_run_over_rmsS'] = round(float(Ar / rmsS), 3)
        r['A_pass_over_rmsS'] = round(float(Ap / rmsS), 3)

        # ---- R global and per band
        Qtot = d['p_Q'].sum(axis=1)
        Rg, sRg = R_and_se(d['Sg'] ** 2, Qtot)
        r['R_global_passages'] = [round(Rg, 4), round(sRg, 4)]
        Qtot_r = d['Qr']
        Rgr, sRgr = R_and_se(d['Sg'] ** 2, Qtot_r)
        r['R_global_runs'] = [round(Rgr, 4), round(sRgr, 4)]
        bands = {}
        for b, nm in enumerate(K_NAMES):
            if d['p_C'][:, b].mean() < 3:
                continue
            Rp, sp_ = R_and_se(d['p_S'][:, b] ** 2, d['p_Q'][:, b])
            Rw, sw_ = R_and_se(d['rw_S'][:, b] ** 2, d['rw_Q'][:, b])
            Rf, sf_ = R_and_se(d['rf_S'][:, b] ** 2, d['rf_Q'][:, b])
            bands[nm] = dict(
                n_pass=round(float(d['p_C'][:, b].mean()), 1),
                mass_share=round(float(d['p_A'][:, b].mean() / Ap), 4),
                R_pass=[round(Rp, 4), round(sp_, 4)],
                R_run_wmean_k=[round(Rw, 4), round(sw_, 4)],
                R_run_firstk=[round(Rf, 4), round(sf_, 4)])
        r['bands'] = bands

        # ---- item 2: variance decomposition and correlation matrix
        S = d['p_S']
        ES2_global = float((d['Sg'] ** 2).mean())
        ES2_bands = float((S ** 2).mean(axis=0).sum())
        EQ = float(Qtot.mean())
        off = ES2_global - ES2_bands
        r['E_S2_global'] = round(ES2_global, 5)
        r['E_S2_bands_sum'] = round(ES2_bands, 5)
        r['E_Q_diagonal'] = round(EQ, 5)
        r['offdiag'] = round(off, 5)
        r['offdiag_frac_of_global'] = round(off / ES2_global, 4)
        r['bands_sum_over_Q'] = round(ES2_bands / EQ, 4)
        C = np.corrcoef(S.T)
        nb = S.shape[1]
        pairs = {}
        cov = np.cov(S.T, ddof=1)
        tot_off = float(cov.sum() - np.trace(cov))
        for i in range(nb):
            for j in range(i + 1, nb):
                if d['p_C'][:, i].mean() < 3 or d['p_C'][:, j].mean() < 3:
                    continue
                pairs[f'{K_NAMES[i]}|{K_NAMES[j]}'] = [round(float(C[i, j]), 4),
                                                       round(float(2 * cov[i, j] / ES2_global), 4)]
        r['corr_pairs_and_share'] = pairs
        r['max_abs_corr'] = round(float(max(abs(v[0]) for v in pairs.values())), 4)
        r['largest_pair_share_of_offdiag'] = round(
            float(max(abs(v[1]) for v in pairs.values()) * ES2_global / abs(tot_off)), 3) \
            if abs(tot_off) > 0 else None

        # ---- item 3: pointwise, structural or statistical
        absS = np.abs(S).sum(axis=1)
        ratio = absS / np.maximum(np.abs(d['Sg']), 1e-12)
        q = np.percentile(ratio, [50, 90, 99])
        r['pointwise_sumabs_over_global'] = dict(
            median=round(float(q[0]), 3), p90=round(float(q[1]), 3), p99=round(float(q[2]), 3),
            max=round(float(ratio.max()), 2), max_over_median=round(float(ratio.max() / q[0]), 2))
        r2 = absS / rmsS
        q2 = np.percentile(r2, [50, 99])
        r['pointwise_sumabs_over_rms'] = dict(
            median=round(float(q2[0]), 3), p99=round(float(q2[1]), 3),
            max=round(float(r2.max()), 3), p99_over_median=round(float(q2[1] / q2[0]), 3))

        # ---- sign-flip null (validates the estimator): R must be 1
        rng = np.random.default_rng(7)
        nulls = []
        for _ in range(5):
            sg = rng.choice([-1.0, 1.0], size=S.shape)
            Sn = S * sg            # band sums with random signs per band
            Rn, _ = R_and_se((Sn.sum(axis=1)) ** 2, Qtot)
            nulls.append(round(float(Rn), 4))
        r['signflip_null_R_global'] = nulls
        out[tag] = r
    print(json.dumps(out, indent=1))


main()
