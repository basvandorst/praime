# Evaluates the registered clauses (PREDICTION.txt) on compare_B.json (measured) and pred_B.json (registered model numbers).
import json, numpy as np
D = "/tmp/claude-1000/s/687288074341/scratchpad/z_roughladder/"
rows = json.load(open(D + "compare_B.json")); pred = json.load(open(D + "pred_B.json")); G = pred["ladder_7_to_prime"]
LEV = ["7", "31", "113", "499", "prime"]
res = {}
def add(tag, ok, txt):
    res.setdefault(tag, []).append(bool(ok)); print(f"  [{'ok ' if ok else 'FAIL'}] {tag}: {txt}")
for r in rows:
    cls = r["cls"]; name = r["name"]; c = pred["cells"][f"{name}|{cls}"]
    print(f"== class {cls} {name}")
    Dro = np.array(r["Dro"]); Dsm = np.array(r["Dsm"]); oro = np.array(r["oro"]); X = np.array(r["X"]); CR = np.array(r["CR"]); CX = np.array(r["CX"])
    for i, z in enumerate(LEV):
        mD = c["mDro"][z]; mS = c["mDsm"][z]
        if cls == 1:
            tol = 0.03 if z == "499" else 0.015
            add("A1", abs(mD / Dro[i] - 1) <= tol, f"D_ro level {z}: model {mD:.4f} meas {Dro[i]:.4f} ({100*(mD/Dro[i]-1):+.2f} %)")
            add("B1", 0 <= Dsm[i] / mS - 1 <= 0.025, f"D_sm level {z}: model {mS:.4f} meas {Dsm[i]:.4f} (meas/model-1 {100*(Dsm[i]/mS-1):+.2f} %)")
        else:
            if z == "7": add("A2", -0.016 <= Dro[i] - mD <= -0.004, f"D_ro level 7: model {mD:.4f} meas {Dro[i]:.4f} (meas-model {Dro[i]-mD:+.4f})")
            else: add("A2", abs(mD - Dro[i]) <= 0.004, f"D_ro level {z}: model {mD:.4f} meas {Dro[i]:.4f} (diff {mD-Dro[i]:+.4f})")
            add("B2", abs(mS - Dsm[i]) <= 0.003, f"D_sm level {z}: model {mS:.4f} meas {Dsm[i]:.4f} (diff {mS-Dsm[i]:+.4f})")
    R = oro - Dro - CR; XR = X - CX
    if cls == 1:
        if name != "L": add("C1", 1.02 <= R[4] / R[0] <= 1.12, f"R_prime/R_7 = {R[4]/R[0]:.4f} (R_7 {R[0]:.4f}, R_prime {R[4]:.4f}; rule {G:.4f})")
        add("C2", 1.03 <= XR[4] / XR[0] <= 1.12, f"XR_prime/XR_7 = {XR[4]/XR[0]:.4f} (XR_7 {XR[0]:.4f}, XR_prime {XR[4]:.4f})")
        se_o = r["oro_se"][4]; se_x = r["X_se"][4]
        if name in ("a0.3", "a1.0"): add("D1", abs(oro[4] - c["oro_prime_pred"]) <= max(2 * se_o, 0.05), f"own_ro prime meas {oro[4]:.4f} pred {c['oro_prime_pred']:.4f} (diff {oro[4]-c['oro_prime_pred']:+.4f}, se {se_o:.3f})")
        else: add("D2", -0.15 <= oro[4] - c["oro_prime_pred"] <= 0.0, f"own_ro prime meas {oro[4]:.4f} pred {c['oro_prime_pred']:.4f} (diff {oro[4]-c['oro_prime_pred']:+.4f}, se {se_o:.3f})")
        add("D3", abs(X[4] - c["X_prime_pred"]) <= max(2 * se_x, 0.08), f"X prime meas {X[4]:.4f} pred {c['X_prime_pred']:.4f} (diff {X[4]-c['X_prime_pred']:+.4f}, se {se_x:.3f})")
        if name != "L": add("F", CX[4] - CX[0] < 0, f"C_X prime - C_X level7 = {CX[4]-CX[0]:+.4f} (model {c['mCX']['prime']:+.4f})")
    else:
        if name in ("a0.3", "a1.0"):
            add("E", 1.25 <= R[4] / R[0] <= 1.75, f"R_prime/R_7 = {R[4]/R[0]:.4f} (R_7 {R[0]:.4f}, R_prime {R[4]:.4f}); generic rule {G:.3f} -> pred own_ro {c['oro_prime_pred']:.4f} vs meas {oro[4]:.4f} (control)")
    print(f"   own_ro meas by level: {np.round(oro,4).tolist()}  X: {np.round(X,4).tolist()}")
print("\nTALLY")
tot = 0; ok = 0
for tag, v in res.items():
    print(f"  {tag}: {sum(v)}/{len(v)}"); tot += len(v); ok += sum(v)
print(f"  all: {ok}/{tot}")
json.dump({k: [int(x) for x in v] for k, v in res.items()}, open(D + "verdict_B.json", "w"), indent=1)
