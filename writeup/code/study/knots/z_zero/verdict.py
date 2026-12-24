import json, sys
m = json.load(open("zero_C_meas.json")); p = json.load(open("zero_C.json"))
names = ["a0.1", "a0.3", "a0.5", "a1.0", "a2.0", "L"]
A = 0; B = 0; C = 0; D1 = 0; D2 = 0; ref = False; rows = []
for cls in (1, 3):
    for n in names:
        k = f"{n}|{cls}"; r = m[k]; q = p[k]
        err = max(2 * r["V_se"], 0.15 * abs(q["V_Z1"]) + 0.03); d = r["V"] - q["V_Z1"]; ok = abs(d) <= err; A += ok
        if cls == 1 and n in ("a2.0", "L"): B += ok
        if cls == 1 and n not in ("a2.0", "L") and abs(d) > 0.10: ref = True
        okC = ""
        if cls == 1:
            okC = abs(r["X"] - q["X_Z1"]) <= 0.2 * abs(q["X_Z1"]); C += okC
        okD1 = okD2 = ""
        if n not in ("a2.0", "L"):
            okD1 = abs(r["Delta_ro"] - q["b_ro"]) <= 0.25 * abs(q["b_ro"]); D1 += okD1
            okD2 = abs(r["Delta_ro_Z1"]) <= 2.0; D2 += okD2
        rows.append(f"{k:7s} V={r['V']:+.3f}±{r['V_se']:.3f} Z1={q['V_Z1']:+.3f} diff={d:+.3f} err={err:.3f} {'PASS' if ok else 'FAIL'} | X={r['X']:+.3f}/{q['X_Z1']:+.3f} {okC} | Delta_ro={r['Delta_ro']:+.2f} b_ro={q['b_ro']:+.2f} {okD1} resid_Z1={r['Delta_ro_Z1']:+.2f} {okD2} | Delta_sm resid={r['Delta_sm_Z1']:+.2f}")
print("\n".join(rows))
print(f"(A) {A}/12  (B) {B}/2  (C) {C}/6  (D) {D1}/8, {D2}/8  refutation: {ref}")
