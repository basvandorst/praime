# Zero-constant synthesis.  argv: tag [prime]   Needs {tag}_int.npz, P_{tag}.json; with 'prime' also {tag}_prime.npz (measurement).
# Variant Z1 (exact squares removed from the reference): S'_part = S^int_part - Q_part per k; J' = J - Nq; delta' = P/J';
#   V^Z1 = F_sm delta' own'_sm + delta' own'_ro + delta' X'.
# Variant Z0 (10i form, b derived): b_ro = -delta E[Q_ro], b_sm = -delta E[Q_sm], delta = P/J;
#   V^Z0 = F_sm delta own_sm^int + delta own_ro^int + delta X^int + (2 b_ro delta E[S_ro^int] + b_ro^2)/P + 2 b_ro delta E[S_sm^int]/P
#          + (2 b_sm delta E[S_sm^int] + b_sm^2)/P + 2 b_sm delta E[S_ro^int]/P + 2 b_sm b_ro / P.
import numpy as np, json, sys, math
tag = sys.argv[1]; meas = len(sys.argv) > 2; F_SM = 1.04
di = np.load(f"{tag}_int.npz"); A = list(di["A"]); names = ["a%.1f" % a for a in A] + ["L"]
ks = di["ks"]; Pj = json.load(open(f"P_{tag}.json"))
dp = np.load(f"{tag}_prime.npz") if meas else None
rng = np.random.default_rng(7); NG = 16; W = rng.multinomial(NG, [1 / NG] * NG, size=300)
out = {}
for cls in (1, 3):
    sel = ks % 4 == cls; nk = int(sel.sum())
    for w, name in enumerate(names):
        key = f"{name}|{cls}"; P = Pj[key]["P"]; r = {"P": P}
        Ssm = di["Ssm"][sel, w, 0]; Sro = di["Sro"][sel, w, 0]; Jsm = di["Nsm"][sel, w, 0]; Jro = di["Nro"][sel, w, 0]
        Qsm = di["Qsm"][sel, w]; Qro = di["Qro"][sel, w]; Nq = di["Nq"][sel, w]
        J = (Jsm + Jro).mean(); d = P / J
        # Z0
        own_sm = ((Ssm ** 2 - Jsm) / J).mean(); own_ro = ((Sro ** 2 - Jro) / J).mean(); X = (2 * Ssm * Sro / J).mean()
        Esm = Ssm.mean(); Ero = Sro.mean(); bro = -d * Qro.mean(); bsm = -d * Qsm.mean()
        V0 = F_SM * d * own_sm + d * own_ro + d * X + (2 * bro * d * Ero + bro ** 2) / P + 2 * bro * d * Esm / P \
             + (2 * bsm * d * Esm + bsm ** 2) / P + 2 * bsm * d * Ero / P + 2 * bsm * bro / P
        V0r = F_SM * d * own_sm + d * own_ro + d * X + (2 * bro * d * Ero + bro ** 2) / P + 2 * bro * d * Esm / P   # rough b only
        X0 = d * X + 2 * bro * d * Esm / P
        # Z1: squares removed (the smooth part of the squares is tiny; remove both)
        Ssm1 = Ssm - Qsm; Sro1 = Sro - Qro; Jq_sm = (di["Nq"][sel, w] * 0)  # counts of squares per part unknown; use Q itself as count proxy
        # square counts per part: squares with gcd(k,s)=1 contribute 1; those with gcd>1 contribute 0 but are still elements. Nq = all squares.
        # For J' use J - Nq (exact element count); the part split of Nq is approximated by Q share (gcd>1 squares are < 2 % of squares).
        J1 = J - Nq.mean(); d1 = P / J1
        fro = Qro.mean() / max(Qro.mean() + Qsm.mean(), 1e-9)
        Jsm1 = Jsm - Nq * (1 - fro); Jro1 = Jro - Nq * fro
        own_sm1 = ((Ssm1 ** 2 - Jsm1) / J1).mean(); own_ro1 = ((Sro1 ** 2 - Jro1) / J1).mean(); X1 = (2 * Ssm1 * Sro1 / J1).mean()
        V1 = F_SM * d1 * own_sm1 + d1 * own_ro1 + d1 * X1
        r.update(J=J, delta=d, delta1=d1, b_ro=bro, b_sm=bsm, EQro=Qro.mean(), EQsm=Qsm.mean(), Nq=Nq.mean(),
                 V_Z0=V0, V_Z0_roughonly=V0r, X_Z0=X0, V_Z1=V1, X_Z1=d1 * X1, own_sm_Z1=F_SM * d1 * own_sm1, own_ro_Z1=d1 * own_ro1,
                 thin_V=d * ((Ssm + Sro) ** 2 - Jsm - Jro).mean() / J, int_V=((Ssm + Sro) ** 2 - Jsm - Jro).mean() / J)
        if meas:
            ssm = dp["Ssm"][sel, w].sum(1); sro = dp["Sro"][sel, w].sum(1); psm = dp["Nsm"][sel, w].sum(1); pro = dp["Nro"][sel, w].sum(1)
            Pm = (psm + pro); S = ssm + sro; Pmm = Pm.mean()
            Vk = (S ** 2 - Pm) / Pm; Vb = []
            for wv in W:
                Sw = (dp["Ssm"][sel, w] + dp["Sro"][sel, w]) @ wv; base = (dp["Nsm"][sel, w] + dp["Nro"][sel, w]) @ (wv ** 2); Pw = (dp["Nsm"][sel, w] + dp["Nro"][sel, w]) @ wv
                Vb.append(((Sw ** 2 - base) / Pw).mean())
            r.update(V=float(Vk.mean()), V_se=float(max(Vk.std() / math.sqrt(nk), np.std(Vb))), Pmeas=float(Pmm),
                     own_sm=float(((ssm ** 2 - psm) / Pm).mean()), own_ro=float(((sro ** 2 - pro) / Pm).mean()), X=float((2 * ssm * sro / Pm).mean()),
                     ESsm=float(ssm.mean()), ESro=float(sro.mean()), Delta_ro=float(sro.mean() - d * Ero), Delta_sm=float(ssm.mean() - d * Esm),
                     Delta_ro_Z1=float(sro.mean() - d1 * Sro1.mean()), Delta_sm_Z1=float(ssm.mean() - d1 * Ssm1.mean()))
        out[key] = {k_: float(v) for k_, v in r.items()}
json.dump(out, open(f"zero_{tag}{'_meas' if meas else ''}.json", "w"), indent=1)
hdr = f"{'win':6s}c |   P    delta  EQro  EQsm |  V_Z1    X_Z1  |  V_Z0  (ro only) | thinV"
if meas: hdr += " |   V_meas  se   diff_Z1  diff_Z0 |  X_meas | Delta_ro(thin,Z1) Delta_sm(thin,Z1)"
print(hdr)
for cls in (1, 3):
    for name in names:
        r = out[f"{name}|{cls}"]
        s = f"{name:6s}{cls} | {r['P']:6.0f} {r['delta']:.4f} {r['EQro']:5.2f} {r['EQsm']:5.2f} | {r['V_Z1']:+.3f} {r['X_Z1']:+.3f} | {r['V_Z0']:+.3f} ({r['V_Z0_roughonly']:+.3f}) | {r['thin_V']:+.3f}"
        if meas: s += f" | {r['V']:+.3f} {r['V_se']:.3f} {r['V']-r['V_Z1']:+.3f} {r['V']-r['V_Z0']:+.3f} | {r['X']:+.3f} | {r['Delta_ro']:+.2f},{r['Delta_ro_Z1']:+.2f}  {r['Delta_sm']:+.2f},{r['Delta_sm_Z1']:+.2f}"
        print(s)
