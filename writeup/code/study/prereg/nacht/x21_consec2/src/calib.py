import sys, math, json
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x21_consec2/src")
from lib21 import *

C = load_const()
MA = parse_model(f"{BASE}/data/modelA_z71_x20heights.txt")
LEN = 4e10
rows, trows = [], []
for k in (13, 14, 15, 16, 17):
    X = 10 ** k
    L = round(math.log(X + LEN / 2), 6)
    d = parse_counts(f"{X20}/data/blind_1e{k}.txt")
    for q in (3, 4, 5, 7, 8):
        dD, n = deltas(d["P"][q], q)
        sig = phi(q) / math.sqrt(n)
        H, S = hlc_pairs(MA, 71, q, L)
        E = rms(H, dD)
        rows.append({"k": k, "q": q, "sig": sig, "E_HLc71": E, "E_S71": rms(S, dD), "E_LOS1": rms(los1(C, q, L), dD), "E_PAIRinf": rms(pairinf(q, L), dD),
                     "excess_over_phi": math.sqrt(max(0, E * E - sig * sig)) / phi(q), "ratio": E / sig})
    for q in (3, 4, 5):
        dD, n = deltas(d["T"][q], q, 3)
        sig = phi(q) ** 1.5 / math.sqrt(n)
        TC, TS = triple_corrected(MA, 71, q, L)
        E = rms(TC, dD)
        trows.append({"k": k, "q": q, "sig": sig, "E_TC71": E, "E_TS71": rms(TS, dD), "E_LOS1": rms(los_triple(C, q, L), dD),
                      "excess_over_phi15": math.sqrt(max(0, E * E - sig * sig)) / phi(q) ** 1.5, "ratio": E / sig})
print("| 1e^k | q | sigma_cell | E_HLc71 | E/sigma | E_SIEVE71 (no tail) | E_LOS1 | E_PAIRinf | excess/phi |")
print("|---|---|---|---|---|---|---|---|---|")
for r in rows:
    print(f"| {r['k']} | {r['q']} | {r['sig']:.1e} | {r['E_HLc71']:.2e} | {r['ratio']:.2f} | {r['E_S71']:.2e} | {r['E_LOS1']:.2e} | {r['E_PAIRinf']:.2e} | {r['excess_over_phi']:.2e} |")
print()
print("| 1e^k | q | sigma_cell | E_TC71 | E/sigma | E_TS71 (no tail) | E_LOS1 | excess/phi^1.5 |")
print("|---|---|---|---|---|---|---|---|")
for r in trows:
    print(f"| {r['k']} | {r['q']} | {r['sig']:.1e} | {r['E_TC71']:.2e} | {r['ratio']:.2f} | {r['E_TS71']:.2e} | {r['E_LOS1']:.2e} | {r['excess_over_phi15']:.2e} |")
cP = max(r["excess_over_phi"] for r in rows)
cT = max(r["excess_over_phi15"] for r in trows)
print(f"\nc_pair = max excess/phi = {cP:.3e}; c_triple = max excess/phi^1.5 = {cT:.3e}")
json.dump({"rows": rows, "trows": trows, "c_pair": cP, "c_triple": cT}, open(f"{BASE}/data/calib_x20blind.json", "w"), indent=1)
