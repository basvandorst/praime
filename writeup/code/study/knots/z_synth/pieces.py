# Per window and class: the exact decomposition V = own_sm + own_ro + X (primes) and the integer analogues, means, Delta_ro,
# mirror counts; bootstrap s.e. for V (16 prime groups, correct baselines).  argv: tag [int-only flag]
import numpy as np, json, sys, math
tag = sys.argv[1]; intonly = len(sys.argv) > 2
di = np.load(f"{tag}_int.npz"); A = list(di["A"]); names = ["a%.1f" % a for a in A] + ["L"]; NW = len(names)
ks = di["ks"]
dp = None if intonly else np.load(f"{tag}_prime.npz")
rng = np.random.default_rng(7); NG = 16; W = rng.multinomial(NG, [1 / NG] * NG, size=300)
out = {}
for cls in (1, 3):
    sel = ks % 4 == cls; nk = int(sel.sum()); kk = ks[sel].astype(float)
    for w, name in enumerate(names):
        r = {}
        Si_sm = di["Ssm"][sel, w, 0]; Si_ro = di["Sro"][sel, w, 0]; Ji_sm = di["Nsm"][sel, w, 0]; Ji_ro = di["Nro"][sel, w, 0]
        J = (Ji_sm + Ji_ro); Jm = J.mean(); Si = Si_sm + Si_ro
        r["J"] = Jm; r["Jsm"] = Ji_sm.mean(); r["Jro"] = Ji_ro.mean()
        r["int_V"] = float(((Si ** 2 - J) / J).mean())
        r["int_own_sm"] = float(((Si_sm ** 2 - Ji_sm) / J).mean()); r["int_own_ro"] = float(((Si_ro ** 2 - Ji_ro) / J).mean())
        r["int_X"] = float((2 * Si_sm * Si_ro / J).mean())
        r["int_ESsm"] = float(Si_sm.mean()); r["int_ESro"] = float(Si_ro.mean())
        r["int_Cro"] = float(di["Cro"][sel, w].mean()); r["int_Csm"] = float(di["Csm"][sel, w].mean())
        if not intonly:
            Ssm = dp["Ssm"][sel, w]; Sro = dp["Sro"][sel, w]; Nsm = dp["Nsm"][sel, w]; Nro = dp["Nro"][sel, w]   # (nk, NG)
            ssm = Ssm.sum(1); sro = Sro.sum(1); psm = Nsm.sum(1); pro = Nro.sum(1); P = psm + pro; Pm = P.mean(); S = ssm + sro
            r["P"] = Pm; r["Psm"] = psm.mean(); r["Pro"] = pro.mean()
            Vk = (S ** 2 - P) / P; r["V"] = float(Vk.mean()); r["V_sek"] = float(Vk.std() / math.sqrt(nk))
            Vb = []
            for wv in W:
                Sw = (Ssm + Sro) @ wv; base = (Nsm + Nro) @ (wv ** 2); Pw = (Nsm + Nro) @ wv
                Vb.append(((Sw ** 2 - base) / Pw).mean())
            r["V_seb"] = float(np.std(Vb)); r["V_se"] = max(r["V_sek"], r["V_seb"])
            r["own_sm"] = float(((ssm ** 2 - psm) / P).mean()); r["own_ro"] = float(((sro ** 2 - pro) / P).mean())
            r["X"] = float((2 * ssm * sro / P).mean())
            Xk = 2 * ssm * sro / P; r["X_sek"] = float(Xk.std() / math.sqrt(nk))
            r["ESsm"] = float(ssm.mean()); r["ESro"] = float(sro.mean())
            r["Cro"] = float(dp["Cro"][sel, w].mean()); r["Csm"] = float(dp["Csm"][sel, w].mean())
            delta = Pm / Jm; r["delta"] = delta
            r["Delta_ro"] = float(r["ESro"] - delta * r["int_ESro"]); r["Delta_ro_se"] = float(sro.std() / math.sqrt(nk))
            r["Delta_sm"] = float(r["ESsm"] - delta * r["int_ESsm"])
            r["thin_own_ro"] = delta * r["int_own_ro"]; r["thin_X"] = delta * r["int_X"]; r["thin_own_sm"] = delta * r["int_own_sm"]
            chi = 1 if cls == 1 else -1
            r["mirror_corr_act"] = chi * (r["Cro"] - delta ** 2 * r["int_Cro"]) / Pm
            r["Xcorr"] = 2 * r["Delta_ro"] * r["ESsm"] / Pm
        out[f"{name}|{cls}"] = r
json.dump(out, open(f"pieces_{tag}{'_int' if intonly else ''}.json", "w"), indent=1)
if not intonly:
    print(f"{'win':5s} c |   V     se  |  own_sm  own_ro    X    | thin: own_sm own_ro  X   | Delta_ro(se)  Xcorr  mirror_corr | own_ro-thin  X-thin")
    for cls in (1, 3):
        for name in names:
            r = out[f"{name}|{cls}"]
            print(f"{name:5s} {cls} | {r['V']:+.3f} {r['V_se']:.3f} | {r['own_sm']:+.3f} {r['own_ro']:+.3f} {r['X']:+.3f} | {r['thin_own_sm']:+.3f} {r['thin_own_ro']:+.3f} {r['thin_X']:+.3f} | {r['Delta_ro']:+.2f}({r['Delta_ro_se']:.2f}) {r['Xcorr']:+.3f} {r['mirror_corr_act']:+.3f} | {r['own_ro']-r['thin_own_ro']:+.3f} {r['X']-r['thin_X']:+.3f}")
