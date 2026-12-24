# Analysis and verdicts of the window test. argv: npz file
import numpy as np, json, sys, math
from scipy.stats import spearmanr
d = np.load(sys.argv[1]); pred = json.load(open("pred.json"))
ks, Sp, Pg, Si, Mi, Bf, Nf, Cg = d["ks"], d["Sp"], d["Pg"], d["Si"], d["Mi"], d["Bf"], d["Nf"], d["Cg"]
A = list(d["A"]); zs = list(d["zs"]); names = ["a%.1f" % a for a in A] + ["L"]; NW = len(names); NG = Sp.shape[2]
rng = np.random.default_rng(1)
W = rng.multinomial(NG, [1 / NG] * NG, size=400)          # bootstrap multiplicities
res = {}
lines = []
for cls in (1, 3):
    sel = ks % 4 == cls; nk = int(sel.sum())
    for w, name in enumerate(names):
        S = Sp[sel, w]; P = Pg[sel, w]                   # (nk, NG)
        Stot = S.sum(1); Ptot = P.sum(1)
        Vk = (Stot ** 2 - Ptot) / Ptot; V = Vk.mean(); se_k = Vk.std() / math.sqrt(nk)
        # prime bootstrap with correct baselines
        Vb = []
        for wv in W:
            Sw = S @ wv; base = P @ (wv ** 2); Pw = P @ wv
            Vb.append(((Sw ** 2 - base) / Pw).mean())
        se_b = float(np.std(Vb))
        se = max(se_k, se_b)
        pr = pred["windows"][f"{name}|{cls}"]
        G, Q = pr["G"], pr["Q"]
        # actual HL pieces
        Pm = Ptot.mean(); kmean = ks[sel].mean()
        C_act = Cg[sel, w].mean() / Pm; G_act = ((1 if cls == 1 else -1) * Cg[sel, w] - (2 * Ptot ** 2 / ks[sel] if cls == 1 else 0)).mean() / Pm
        own_act = ((Bf[sel, w] ** 2 - Nf[sel, w])).mean() / Pm
        cross_act = (2 * Bf[sel, w] * (Stot - Bf[sel, w])).mean() / Pm
        R = V - G; kappa = R / Q if Q > 1e-6 else float("nan")
        rec = dict(V=V, se_k=se_k, se_b=se_b, G=G, Q=Q, R=R, kappa=kappa, C_act=C_act, G_act=G_act, own_act=own_act, cross_act=cross_act, P=Pm, nk=nk,
                   Nfam=Nf[sel, w].mean(), Bfam=Bf[sel, w].mean())
        ints = {}
        for zi, z in enumerate(zs):
            Vz = (Si[sel, w, zi] ** 2 / Mi[sel, w, zi]) - 1; ints[int(z)] = (float(Vz.mean()), float(Vz.std() / math.sqrt(nk)), pr["formula"][str(z)])
        rec["int"] = ints
        res[f"{name}|{cls}"] = rec
        lines.append(f"{name:5s} cls {cls}: V={V:+.4f} ±{se_k:.4f}(k) ±{se_b:.4f}(boot) | G={G:+.4f} (act {G_act:+.4f}, C/P act {C_act:.4f}) Q={Q:+.4f} (own act {own_act:+.4f}, cross act {cross_act:+.4f}, Nfam {Nf[sel,w].mean():.1f}) | R=V-G={R:+.4f} kappa={kappa:+.3f}")
        lines.append("        int/sieved direct vs formula: " + "  ".join(f"z{z}: {ints[int(z)][0]:+.4f}±{ints[int(z)][1]:.4f} vs {ints[int(z)][2]:+.4f}" for z in zs))
print("\n".join(lines))
# verdicts
v = {}
r = res["L|1"]; v["A"] = abs(r["V"] - r["G"]) <= 0.10; v["A'"] = abs(r["V"] - r["G"] - r["Q"]) <= 0.10; v["kappa_L"] = r["kappa"]
r3 = res["a0.3|1"]; v["B0"] = abs(r3["R"] - r3["Q"]) <= 0.10
order = names; Delta = [res[f"{n}|1"]["Q"] - res[f"{n}|1"]["R"] for n in order]
rho = spearmanr(range(NW), Delta).correlation; v["B_spearman"] = float(rho); v["B_gap"] = Delta[-1] - Delta[2]; v["B"] = (rho >= 0.7) and (Delta[-1] - Delta[2] >= 0.15)
v["C"] = [bool(abs(res[f"{n}|3"]["V"] - res[f"{n}|3"]["G"]) <= 0.03) for n in names[:5]]
npass = 0; fails = []
for cls in (1, 3):
    for n in names:
        for z in zs:
            a, se, f = res[f"{n}|{cls}"]["int"][int(z)]
            if abs(a - f) <= max(2 * se, 0.02): npass += 1
            else: fails.append((n, cls, int(z), round(a, 4), round(f, 4), round(se, 4)))
v["D_pass"] = npass; v["D"] = npass >= 58; v["D_fails"] = fails
v["E"] = bool(res["L|1"]["V"] < 0 and res["L|3"]["V"] < 0)
v["Delta"] = dict(zip(order, [round(x, 4) for x in Delta]))
print("\nVERDICTS"); print(json.dumps(v, indent=1, default=str))
json.dump({"res": res, "verdicts": v}, open("analysis.json", "w"), indent=1, default=str)
