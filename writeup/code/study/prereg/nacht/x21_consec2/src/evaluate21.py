import sys, math, json, os
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x21_consec2/src")
from lib21 import *

P = json.load(open(f"{BASE}/PREDICTIONS_x21.json"))
conv = lambda d: {tuple(int(x) for x in k.split(",")): v for k, v in d.items()}
rows, trows, gates = [], [], {}
for w, W in P["windows"].items():
    path = f"{BASE}/data/blind_{w}.txt"
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        continue
    d = parse_counts(path)
    gm = parse_counts(f"{BASE}/data/blind_gate_mr_{w}.txt")
    gs = parse_counts(f"{BASE}/data/blind_gate_sieve_{w}.txt")
    gates[w] = {"mr_primes": gm["primes"], "sieve_primes": gs["primes"], "tables_equal": gm["P"] == gs["P"] and gm["T"] == gs["T"]}
    for qs, W2 in W["P"].items():
        q = int(qs)
        dD, n = deltas(d["P"][q], q)
        sig = phi(q) / math.sqrt(n)
        X = {k: conv(W2[k]) for k in ("HLc", "LOS1", "PAIRinf", "SIEVE113", "HLc23", "HLc71")}
        E = {k: rms(v, dD) for k, v in X.items()}
        u = math.sqrt(W2["u_sampling"] ** 2 + W2["u_zdrift_71_113"] ** 2)
        diag = [k for k in dD if k[0] == k[1]]
        md = lambda dd: sum(dd[k] for k in diag) / len(diag)
        wrong_los = sum(1 for k in dD if (dD[k] > 0) != (X["LOS1"][k] > 0))
        wrong_hlc = sum(1 for k in dD if (dD[k] > 0) != (X["HLc"][k] > 0))
        rows.append({"w": w, "q": q, "N": n, "sig": sig, "u": u, "tol": W2["tol"], "rmsbias": rms({k: 0 for k in dD}, dD), "E": E,
                     "md_data": md(dD), "md_hlc": md(X["HLc"]), "md_los": md(X["LOS1"]), "wrong_los": wrong_los, "wrong_los_pred": W2["LOS1_wrong_sign_pred"], "wrong_hlc": wrong_hlc, "cells": len(dD)})
        if q == 5:
            same = sum(d["P"][5][(a, a)] for a in range(1, 5)) / n
            fr = lambda dd: sum((1 + dd[(a, a)]) / 16 for a in range(1, 5))
            rows[-1]["lastdigit_same"] = {"data": same, "HLc": fr(X["HLc"]), "LOS1": fr(X["LOS1"])}
    for qs, W3 in W["T"].items():
        q = int(qs)
        dD, n = deltas(d["T"][q], q, 3)
        sig = phi(q) ** 1.5 / math.sqrt(n)
        X = {k: conv(W3[k]) for k in ("TC", "TS113", "LOS1", "TC71")}
        trows.append({"w": w, "q": q, "N": n, "sig": sig, "tol": W3["tol"], "E": {k: rms(v, dD) for k, v in X.items()}})

out = []
pr = out.append
pr(f"gates on [X, X+1e6): {json.dumps(gates)}")
pr("")
pr("| window | q | pairs | sigma_cell | tol | RMS bias | E_HLc | E/tol | E/sqrt(s^2+u^2) | E_LOS1 | E_PAIRinf | E_SIEVE113 | E_HLc23 | E_HLc71 | diag data | diag HLc | diag LOS1 | LOS1 wrong sign (pred.) |")
pr("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
for r in rows:
    E = r["E"]
    pr(f"| {r['w']} | {r['q']} | {r['N']:.4g} | {r['sig']:.1e} | {r['tol']:.1e} | {r['rmsbias']:.5f} | {E['HLc']:.2e} | {E['HLc']/r['tol']:.2f} | {E['HLc']/math.hypot(r['sig'], r['u']):.2f} | {E['LOS1']:.2e} | {E['PAIRinf']:.2e} | {E['SIEVE113']:.2e} | {E['HLc23']:.2e} | {E['HLc71']:.2e} | {r['md_data']:+.5f} | {r['md_hlc']:+.5f} | {r['md_los']:+.5f} | {r['wrong_los']}/{r['cells']} ({r['wrong_los_pred']}) |")
pr("")
pr("| window | q (triples) | triples | sigma_cell | tol | E_TC | E/tol | E/sigma | E_TS113 | E_TC71 | E_LOS1 |")
pr("|---|---|---|---|---|---|---|---|---|---|---|")
for t in trows:
    E = t["E"]
    pr(f"| {t['w']} | {t['q']} | {t['N']:.4g} | {t['sig']:.1e} | {t['tol']:.1e} | {E['TC']:.2e} | {E['TC']/t['tol']:.2f} | {E['TC']/t['sig']:.2f} | {E['TS113']:.2e} | {E['TC71']:.2e} | {E['LOS1']:.2e} |")
pr("")
for r in rows:
    if "lastdigit_same" in r:
        s = r["lastdigit_same"]
        pr(f"same last digit share at {r['w']}: data {s['data']:.5f}, HLc {s['HLc']:.5f}, LOS1 {s['LOS1']:.5f} (null 0.25)")
n, nt = len(rows), len(trows)
ok_g = all(g["tables_equal"] and g["mr_primes"] == g["sieve_primes"] for g in gates.values())
S1 = all(r["rmsbias"] > 50 * r["sig"] for r in rows)
s2 = sum(r["E"]["HLc"] <= r["tol"] for r in rows)
s2h = all(r["E"]["HLc"] <= 2 * r["tol"] for r in rows)
s2s = sum(r["E"]["HLc"] <= 2 * math.hypot(r["sig"], r["u"]) for r in rows)
s3 = sum(r["E"]["HLc"] < r["E"]["LOS1"] / 10 for r in rows)
s4 = sum(r["E"]["HLc"] < r["E"]["PAIRinf"] / 4 for r in rows)
s5 = sum(t["E"]["TC"] <= t["tol"] for t in trows)
s5h = all(t["E"]["TC"] <= 2 * t["tol"] for t in trows)
s6 = sum(t["E"]["TC"] < t["E"]["TS113"] for t in trows)
fresh = [r for r in rows if r["q"] in (9, 11, 16)]
s8 = sum(r["E"]["HLc71"] <= r["tol"] for r in rows)
s7 = sum(r["E"]["HLc"] <= r["tol"] for r in fresh)
pr("")
pr(f"cases evaluated: {n} pair cases, {nt} triple cases; gates all equal: {ok_g}")
pr(f"S1 null rejected (RMS bias > 50 sigma) in all: {'PASS' if S1 else 'FAIL'}")
pr(f"S2 (primary) E_HLc <= tol in {s2}/{n} (need >= n-2), all <= 2 tol: {s2h}: {'PASS' if s2 >= n - 2 and s2h else 'FAIL'}")
pr(f"S2s (sharp) E_HLc <= 2 sqrt(sigma^2+u^2) in {s2s}/{n} (need >= {math.ceil(n * 20 / 24)}): {'PASS' if s2s >= math.ceil(n * 20 / 24) else 'FAIL'}")
pr(f"S3 E_HLc < E_LOS1/10 in {s3}/{n}: {'PASS' if s3 >= n - 2 else 'FAIL'}")
pr(f"S4 E_HLc < E_PAIRinf/4 in {s4}/{n}: {'PASS' if s4 >= n - 2 else 'FAIL'}")
pr(f"S5 triples E_TC <= tol_T in {s5}/{nt} (need >= nt-1), all <= 2 tol_T: {s5h}: {'PASS' if s5 >= nt - 1 and s5h else 'FAIL'}")
pr(f"S6 triples tail correction helps (E_TC < E_TS113) in {s6}/{nt} (need >= {math.ceil(nt * 7 / 9)}): {'PASS' if s6 >= math.ceil(nt * 7 / 9) else 'FAIL'}")
pr(f"S7 fresh moduli 9, 11, 16: E_HLc <= tol in {s7}/{len(fresh)} (need all but at most 1): {'PASS' if s7 >= len(fresh) - 1 else 'FAIL'}")
pr(f"S8 (secondary) HLc71 (z=71 variant) <= tol in {s8}/{n}: {'PASS' if s8 >= n - 2 else 'FAIL'}")
print("\n".join(out))
open(f"{BASE}/data/blind_eval.md", "w").write("\n".join(out) + "\n")
json.dump({"rows": rows, "trows": trows, "gates": gates}, open(f"{BASE}/data/blind_eval.json", "w"), indent=1, default=str)
