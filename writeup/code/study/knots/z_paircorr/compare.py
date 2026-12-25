# Compare the registered ladder predictions (ladder_D.json, PREDICTION.txt) with the primes measured on the fresh cell (D_prime.npz).
import numpy as np, json, math
d = json.load(open("ladder_D.json")); dp = np.load("D_prime.npz"); ks = dp["ks"]
L = d["a0.3|1"]["levels"]; i7 = 0; i31 = L.index(31); i113 = L.index(113)
names = ["a0.1", "a0.3", "a0.5", "a1.0", "a2.0", "L"]
rows = []; passes = []
for cls in (1, 3):
    sel = ks % 4 == cls
    for w, name in enumerate(names):
        r = d[f"{name}|{cls}"]
        ssm = dp["Ssm"][sel, w].sum(1); sro = dp["Sro"][sel, w].sum(1); Pm = (dp["Nsm"][sel, w] + dp["Nro"][sel, w]).sum(1)
        S = ssm + sro; V = float(((S ** 2 - Pm) / Pm).mean()); Vse = float(((S ** 2 - Pm) / Pm).std() / math.sqrt(sel.sum()))
        X = float((2 * ssm * sro / Pm).mean()); Xse = float((2 * ssm * sro / Pm).std() / math.sqrt(sel.sum()))
        rows.append((name, cls, X, Xse, r["X"][i7], r["X"][i31], r["X"][i113], V, Vse, r["V"][i7], r["V"][i31], r["V"][i113]))
print(f"{'win':5s}c |  X_meas  se  |  X_7    X_31   X_113 |  V_meas  se  |  V_7    V_31   V_113 | dV31")
for t in rows:
    print(f"{t[0]:5s}{t[1]} | {t[2]:+.3f} {t[3]:.3f} | {t[4]:+.3f} {t[5]:+.3f} {t[6]:+.3f} | {t[7]:+.3f} {t[8]:.3f} | {t[9]:+.3f} {t[10]:+.3f} {t[11]:+.3f} | {t[7]-t[10]:+.3f}")
c1 = {t[0]: t for t in rows if t[1] == 1}; c3 = {t[0]: t for t in rows if t[1] == 3}
res = {}
# (A)
A1 = all(c1[n][2] < c1[n][4] for n in names)
A2 = all(abs(c1[n][2] - c1[n][5]) < abs(c1[n][2] - c1[n][4]) for n in ["a1.0", "a2.0", "L"])
res["A"] = (A1, A2)
# (B)
B1 = [abs(c1[n][2] - c1[n][5]) < 2 * max(0.03, 0.05 * abs(c1[n][5])) for n in names[:4]]
B2 = [abs(c1[n][2] - c1[n][5]) < 0.06 * abs(c1[n][5]) for n in ["a2.0", "L"]]
res["B"] = (B1, B2)
# (C)
C1 = [abs(c1[n][7] - c1[n][10]) < max(2 * c1[n][8], 0.05) for n in names[:4]]
C2 = abs(c1["a2.0"][7] - c1["a2.0"][10]) < abs(c1["a2.0"][7] - c1["a2.0"][9])
res["C"] = (C1, C2)
# (D)
D1 = [abs(c3[n][7] - c3[n][10]) < 0.03 for n in names[:4]]
D2 = [abs(c3[n][7] - c3[n][10]) < 0.03 for n in ["a2.0", "L"]]
res["D"] = (D1, D2)
# (E)
E = {}
for n in ["a2.0", "L"]:
    ratio = (c1[n][2] - c1[n][4]) / (c1[n][5] - c1[n][4]); E[n] = (ratio, 1.0 <= ratio <= 2.0)
res["E"] = E
ref = [c1[n][2] > c1[n][4] for n in ["a2.0", "L"]] + [abs(c1["a2.0"][2] - c1["a2.0"][5]) > 0.10 * abs(c1["a2.0"][5])]
print("clauses:", json.dumps(res, default=str)); print("refutation triggers:", ref)
json.dump(dict(rows=rows, clauses=res, refutation=ref), open("compare_D.json", "w"), indent=1, default=str)
