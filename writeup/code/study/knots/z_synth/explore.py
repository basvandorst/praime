import numpy as np, json, math
di = np.load("A_int.npz"); dp = np.load("A_prime.npz"); ks = di["ks"]; A = list(di["A"]); names = ["a%.1f" % a for a in A] + ["L"]
for cls in (1, 3):
    sel = ks % 4 == cls
    for w, name in enumerate(names):
        Si_sm = di["Ssm"][sel, w, 0]; Si_ro = di["Sro"][sel, w, 0]; J = (di["Nsm"][sel, w, 0] + di["Nro"][sel, w, 0]).mean()
        ssm = dp["Ssm"][sel, w].sum(1); sro = dp["Sro"][sel, w].sum(1); P = (dp["Nsm"][sel, w] + dp["Nro"][sel, w]).sum(1); Pm = P.mean(); Pro = dp["Nro"][sel, w].sum(1).mean()
        d = Pm / J
        # regression of prime rough part on integer rough part
        a_ro, b_ro = np.polyfit(Si_ro, sro, 1); a_sm, b_sm = np.polyfit(Si_sm, ssm, 1)
        res = sro - (a_ro * Si_ro + b_ro); nv = res.var()
        own_ro = ((sro ** 2 - Pro) / P).mean()
        pred_ro = (a_ro ** 2 * (Si_ro ** 2).mean() + 2 * a_ro * b_ro * Si_ro.mean() + b_ro ** 2 + nv - Pro) / Pm
        thin_noise = d * (1 - d) * (di["Nro"][sel, w, 0]).mean()
        print(f"{name:5s} c{cls}: delta={d:.4f} slope_ro={a_ro:.4f} ({a_ro/d:.3f} delta) b_ro={b_ro:+.1f} | slope_sm={a_sm:.4f} ({a_sm/d:.3f}) b_sm={b_sm:+.1f} | ESro_p={sro.mean():+.1f} ESro_int={Si_ro.mean():+.1f} ESsm_p={ssm.mean():+.1f} | own_ro={own_ro:+.3f} regr_pred={pred_ro:+.3f} noisevar={nv:.0f} thin_noise={thin_noise:.0f} corr={np.corrcoef(Si_ro, sro)[0,1]:.3f}")
