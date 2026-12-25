# register.py: write register.json and PREDICTION.txt for the fresh cell B from pred_B.json and training errors (meas_A.json, pred_A.json).
import json, math, numpy as np, subprocess, hashlib
pA = json.load(open("pred_A.json")); mA = json.load(open("meas_A.json")); pB = json.load(open("pred_B.json"))
edges = np.array(pB["edges"]); NB = len(edges) - 1
scale = math.sqrt(pA["P"] / pB["P"])
reg = {}; lines = []
lines.append("REGISTERED PREDICTION, z_profile: zero-constant thinning of the level-31 sieved-integer column, whole profile.")
lines.append(f"Fresh cell [{pB['X1']},{pB['X2']}), primes p = 1 mod 4, P = {pB['P']}, reference J = {pB['J']}, delta = {pB['delta']:.5f}.")
lines.append("V_pred(k) = delta (S_ref(k)^2 - J)/J, band mean over sampled odd squarefree k (seed 20261225, <= 4000 per 1/6-octave bin and class).")
lines.append("Error per bin = max(2*sqrt(se_boot_train^2*P_A/P_B + se_k_meas_train^2 + se_k_pred^2), 0.03 + 0.15|V_pred|).")
lines.append("Clauses: (A) >= 80 % of the 31 bins within the error, each class; (B) dip bins r in [1.26, 2.0] (bins 14-17) negative in both classes and within the error;")
lines.append("(C) class-1 b=5 feature (bin with r in [4.49, 5.04) above its two neighbours) and class-3 b=3 ([2.83,3.17)) and b=7 ([6.35,7.13)) features present in prediction and measurement within the error; (D) bins r in [6, 9] (26-30) within 0.03 of prediction (absolute).")
lines.append("bin r_lo r_hi | V1pred err1 | V3pred err3")
for b in range(NB):
    row = f"{b:2d} {edges[b]:.3f} {edges[b+1]:.3f} |"
    for cls in (1, 3):
        p = pB["bins"][f"{cls}|{b}"]; a = mA["bins"][f"{cls}|{b}"]; pa = pA["bins"][f"{cls}|{b}"]
        se = math.sqrt((a["se_boot"] * scale) ** 2 + a["se_k"] ** 2 + p["se_k"] ** 2)
        err = max(2 * se, 0.03 + 0.15 * abs(p["Vpred"]))
        reg[f"{cls}|{b}"] = dict(Vpred=p["Vpred"], err=err)
        row += f" {p['Vpred']:+.4f} {err:.4f} |"
    lines.append(row)
txt = "\n".join(lines) + "\n"
open("PREDICTION.txt", "w").write(txt)
json.dump(reg, open("register.json", "w"), indent=1)
d = subprocess.run(["date", "-u"], capture_output=True, text=True).stdout.strip()
sha = hashlib.sha256(txt.encode()).hexdigest()
open("PREDICTION.txt", "a").write(f"registered {d}\nsha256 of the text above: {sha}\n")
open("PREDICTION.sha", "w").write(sha + "\n")
print(d, sha)
