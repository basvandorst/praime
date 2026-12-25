# compare.py tag [train_tag]: table of V_meas vs V_pred per bin and class; pulls; feature checks.
import json, sys, math, numpy as np
tag = sys.argv[1]; pred = json.load(open(f"pred_{tag}.json")); meas = json.load(open(f"meas_{tag}.json"))
edges = np.array(pred["edges"]); NB = len(edges) - 1
reg = json.load(open("register.json")) if len(sys.argv) > 2 and sys.argv[2] == "reg" else None
print(f"cell [{pred['X1']},{pred['X2']}) J={pred['J']} P={pred['P']} delta={pred['delta']:.4f}")
print("bin  r_lo   r_hi  | V1meas  se    V1pred  se_k  pull | V3meas  se    V3pred  se_k  pull")
pulls = {1: [], 3: []}; passes = {1: 0, 3: 0}
for b in range(NB):
    row = f"{b:2d} {edges[b]:6.3f} {edges[b+1]:6.3f} |"
    for cls in (1, 3):
        p = pred["bins"][f"{cls}|{b}"]; m = meas["bins"][f"{cls}|{b}"]
        se = math.sqrt(m["se_boot"] ** 2 + m["se_k"] ** 2 + p["se_k"] ** 2)
        d = m["Vmeas"] - p["Vpred"]; pull = d / se; pulls[cls].append(pull)
        flag = ""
        if reg is not None:
            err = reg[f"{cls}|{b}"]["err"]; ok = abs(d) <= err; passes[cls] += ok; flag = " P" if ok else " F"
        row += f" {m['Vmeas']:+.3f} {m['se_boot']:.3f} {p['Vpred']:+.3f} {p['se_k']:.3f} {pull:+5.1f}{flag} |"
    print(row)
for cls in (1, 3):
    a = np.abs(pulls[cls]); print(f"class {cls}: mean |pull| {a.mean():.2f}, bins with |pull|<2: {(a<2).sum()}/{NB}, chi2/dof {np.mean(np.array(pulls[cls])**2):.2f}")
    if reg is not None: print(f"class {cls}: registered within-error passes {passes[cls]}/{NB}")
