import sys, math, json, os
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x20_consecutive/src")
from analyze import parse_pairs, deltas, rms, phi, BASE

P = json.load(open(f"{BASE}/PREDICTIONS_x20.json"))
T = {3: 5e-4, 4: 5e-4, 5: 1e-3, 8: 1e-3, 7: 2e-3}
conv = lambda d, n: {tuple(int(x) for x in k.split(",")): v for k, v in d.items()}
rows, trows = [], []
signs_tot = signs_ok = 0
diag_neg_all = True
gates = {}
for w, W in P.items():
    path = f"{BASE}/data/blind_{w}.txt"
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        continue
    d = parse_pairs(path)[-1]
    gm = open(f"{BASE}/data/blind_gate_mr_{w}.txt").read().split()
    gs = parse_pairs(f"{BASE}/data/blind_gate_sieve_{w}.txt")[-1]
    gates[w] = (int(gm[1]), gs["primes"])
    for qs, W2 in W["P"].items():
        q = int(qs)
        dD, n = deltas(d["P"][q], q)
        sig = phi(q) / math.sqrt(n)
        X = {k: conv(W2[k], 2) for k in ("LOS1", "PAIRinf", "HLc")}
        E = {k: rms(v, dD) for k, v in X.items()}
        diag = [k for k in dD if k[0] == k[1]]
        md = lambda dd: sum(dd[k] for k in diag) / len(diag)
        for k in dD:
            signs_tot += 1
            signs_ok += (dD[k] > 0) == (X["LOS1"][k] > 0)
        if any(dD[k] >= 0 for k in diag):
            diag_neg_all = False
        rows.append({"w": w, "q": q, "N": n, "sig": sig, "rmsbias": rms({k: 0 for k in dD}, dD), "E": E, "md_data": md(dD), "md": {k: md(v) for k, v in X.items()}, "tol": max(3 * sig, T[q])})
    for qs, W3 in W["T"].items():
        q = int(qs)
        dD, n = deltas(d["T"][q], q, 3)
        X = {k: conv(W3[k], 3) for k in ("SIEVE23", "LOS1")}
        trows.append({"w": w, "q": q, "N": n, "E": {k: rms(v, dD) for k, v in X.items()}})

out = []
pr = lambda s: out.append(s)
pr(f"gates (MR count, sieve count) on [X, X+1e6): {gates}")
pr("| window | q | pairs | sigma_cell | RMS bias | E_LOS1 | E_PAIRinf | E_HLc | tol R4 | diag data | diag LOS1 | diag PAIRinf | diag HLc |")
pr("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    pr(f"| {r['w']} | {r['q']} | {r['N']:.4g} | {r['sig']:.1e} | {r['rmsbias']:.5f} | {r['E']['LOS1']:.5f} | {r['E']['PAIRinf']:.5f} | {r['E']['HLc']:.5f} | {r['tol']:.1e} | {r['md_data']:+.5f} | {r['md']['LOS1']:+.5f} | {r['md']['PAIRinf']:+.5f} | {r['md']['HLc']:+.5f} |")
pr("")
pr("| window | q (triples) | triples | E_LOS1 | E_SIEVE23 |")
pr("|---|---|---|---|---|")
for r in trows:
    pr(f"| {r['w']} | {r['q']} | {r['N']:.4g} | {r['E']['LOS1']:.5f} | {r['E']['SIEVE23']:.5f} |")
n = len(rows)
R1 = all(r["rmsbias"] > 50 * r["sig"] for r in rows)
R2 = diag_neg_all and signs_ok >= 0.9 * signs_tot
R3 = all(r["md_data"] - r["md"]["LOS1"] < 0 for r in rows)
r4ok = sum(r["E"]["HLc"] <= r["tol"] for r in rows)
r4hard = all(r["E"]["HLc"] <= 2 * r["tol"] for r in rows)
R4 = r4ok >= n - 2 and r4hard
r5 = sum(r["E"]["HLc"] < r["E"]["LOS1"] / 10 for r in rows)
r6 = sum(r["E"]["HLc"] < r["E"]["PAIRinf"] / 4 for r in rows)
lim = {3: 0.004, 4: 0.004, 5: 0.005}
r7 = sum(t["E"]["SIEVE23"] < t["E"]["LOS1"] / 2 and t["E"]["SIEVE23"] <= lim[t["q"]] for t in trows)
r8 = sum(r["md_data"] - r["md"]["HLc"] < 0 for r in rows if r["q"] == 7)
pr("")
pr(f"cases evaluated: {n} pair cases, {len(trows)} triple cases")
pr(f"R1 null rejected (RMS bias > 50 sigma, all): {'PASS' if R1 else 'FAIL'}")
pr(f"R2 diag all negative={diag_neg_all}, LOS1 sign agreement {signs_ok}/{signs_tot}: {'PASS' if R2 else 'FAIL'}")
pr(f"R3 data more biased on diagonal than LOS1 in all cases: {'PASS' if R3 else 'FAIL'}")
pr(f"R4 HLc within tolerance in {r4ok}/{n}, none beyond 2x: {r4hard}: {'PASS' if R4 else 'FAIL'}")
pr(f"R5 E_HLc < E_LOS1/10 in {r5}/{n}: {'PASS' if r5 >= n - 2 else 'FAIL'}")
pr(f"R6 E_HLc < E_PAIRinf/4 in {r6}/{n}: {'PASS' if r6 >= n - 2 else 'FAIL'}")
pr(f"R7 triples ok in {r7}/{len(trows)}: {'PASS' if r7 >= len(trows) - 1 else 'FAIL'}")
pr(f"R8 (exploratory) q=7 data more biased than HLc in {r8}/{sum(1 for r in rows if r['q']==7)}: {'PASS' if r8 >= 4 else 'FAIL'}")
print("\n".join(out))
json.dump({"rows": rows, "trows": trows, "gates": gates}, open(f"{BASE}/data/blind_eval.json", "w"), indent=1, default=str)
