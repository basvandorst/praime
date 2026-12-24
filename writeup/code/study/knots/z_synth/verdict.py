# Verdicts for the registered synthesis test on the fresh cell. argv: tag
import numpy as np, json, sys, math
tag = sys.argv[1]
m = json.load(open(f"pieces_{tag}.json")); p = json.load(open(f"pred_{tag}.json"))
di = np.load(f"{tag}_int.npz"); dp = np.load(f"{tag}_prime.npz"); ks = di["ks"]; A = list(di["A"]); names = ["a%.1f" % a for a in A] + ["L"]
rows = []; passA = 0; passA_small = 0; passC = 0; passD_slope = 0; passD_b = 0; passE = 0; refute = False
bvals = {}
for cls in (1, 3):
    sel = ks % 4 == cls
    for w, name in enumerate(names):
        key = f"{name}|{cls}"; r = m[key]; q = p[key]
        err = max(2 * r["V_se"], 0.15 * abs(q["V"]) + 0.03); ok = abs(r["V"] - q["V"]) <= err
        passA += ok
        if name != "a2.0" and name != "L": passA_small += ok
        if cls == 1 and name not in ("a2.0", "L") and abs(r["V"] - q["V"]) > 0.10: refute = True
        # C
        if cls == 1:
            tol = 0.20 if name not in ("a2.0", "L") else 0.25
            okC = abs(r["X"] - q["X"]) <= tol * abs(q["X"]); passC += okC
            okE = abs(r["own_sm"] - q["own_sm"]) <= 0.06 * abs(q["own_sm"]); passE += okE
        else: okC = okE = None
        # D
        Si_ro = di["Sro"][sel, w, 0]; sro = dp["Sro"][sel, w].sum(1); P = (dp["Nsm"][sel, w] + dp["Nro"][sel, w]).sum(1).mean()
        a_ro, b_ro = np.polyfit(Si_ro, sro, 1); ratio = a_ro / r["delta"]
        okS = 0.95 <= ratio <= 1.10; passD_slope += okS
        if not (0.9 <= ratio <= 1.15): refute = True
        bP = b_ro / P; se_b = sro.std() / math.sqrt(sel.sum())
        bvals[key] = (b_ro, se_b)
        if name not in ("a2.0", "L"): passD_b += (-0.0022 <= bP <= -0.0011)
        rows.append(f"{key:7s} V={r['V']:+.3f}±{r['V_se']:.3f} syn={q['V']:+.3f} diff={r['V']-q['V']:+.3f} err={err:.3f} {'PASS' if ok else 'FAIL'} | X={r['X']:+.3f}/{q['X']:+.3f} {'' if okC is None else ('ok' if okC else 'FAIL')} own_sm={r['own_sm']:+.3f}/{q['own_sm']:+.3f} {'' if okE is None else ('ok' if okE else 'FAIL')} | slope/delta={ratio:.3f} {'ok' if okS else 'FAIL'} b/P={bP:+.5f} Delta_ro={r['Delta_ro']:+.1f}")
print("\n".join(rows))
B_sign = m["a1.0|1"]["V"] > 0 and m["a2.0|1"]["V"] < 0
clsind = sum(1 for n in names if abs(bvals[f"{n}|1"][0] - bvals[f"{n}|3"][0]) < 3 * math.hypot(bvals[f"{n}|1"][1], bvals[f"{n}|3"][1]))
print(f"\n(A) {passA}/12 within err; a<=1 entries {passA_small}/8.  (B) sign change: {'PASS' if B_sign else 'FAIL'} (V_1(1.0)={m['a1.0|1']['V']:+.3f}, V_1(2.0)={m['a2.0|1']['V']:+.3f}).")
print(f"(C) X within tolerance: {passC}/6.  (D) slope in [0.95,1.10] delta: {passD_slope}/12; b/P in band (a<=1): {passD_b}/8; class-independent b: {clsind}/6.  (E) own_sm within 6 %: {passE}/6.  Refutation triggered: {refute}")
