import json, math, sys
sys.path.insert(0, "/home/bas/tien-experimenten/nacht/x22_consec_paper")
from check_x22 import read_counts, delta, rms, keyed, units, same_digit_share, X20, X21
P20 = json.load(open(f"{X20}/PREDICTIONS_x20.json"))
P21 = json.load(open(f"{X21}/PREDICTIONS_x21.json"))["windows"]
print("| window | L | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_HLc (z=23) | E_HLc/sigma |")
print("|---|---|---|---|---|---|---|---|---|")
for w, W in P20.items():
    b = read_counts(f"{X20}/data/blind_{w}.txt")[-1]
    for q, W2 in W["P"].items():
        dD, n = delta(b["P"][int(q)], int(q))
        s = len(units(int(q))) / math.sqrt(n)
        E = {m: rms(keyed(W2[m]), dD) for m in ("LOS1", "PAIRinf", "HLc")}
        print(f"| [{w}, +4e10) | {W['L']:.2f} | {q} | {n:.3e} | {s:.1e} | {E['LOS1']:.2e} | {E['PAIRinf']:.2e} | {E['HLc']:.2e} | {E['HLc']/s:.1f} |")
print()
print("| window | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_SIEVE113 | E_HLc (z=113) | E_HLc/sigma |")
print("|---|---|---|---|---|---|---|---|---|")
for w, W in P21.items():
    b = read_counts(f"{X21}/data/blind_{w}.txt")[-1]
    for q, W2 in W["P"].items():
        dD, n = delta(b["P"][int(q)], int(q))
        s = len(units(int(q))) / math.sqrt(n)
        E = {m: rms(keyed(W2[m]), dD) for m in ("LOS1", "PAIRinf", "SIEVE113", "HLc")}
        print(f"| [{w}, +1e11) | {q} | {n:.3e} | {s:.1e} | {E['LOS1']:.2e} | {E['PAIRinf']:.2e} | {E['SIEVE113']:.2e} | {E['HLc']:.2e} | {E['HLc']/s:.2f} |")
print()
print("| window | data | HLc | LOS1 | PAIRinf |")
print("|---|---|---|---|---|")
for P, base, ws in ((P20, X20, list(P20)), (P21, X21, list(P21))):
    for w in ws:
        W = P[w]
        b = read_counts(f"{base}/data/blind_{w}.txt")[-1]
        dD, n = delta(b["P"][5], 5)
        W2 = W["P"]["5"]
        print(f"| {w} | {same_digit_share(dD):.5f} | {same_digit_share(keyed(W2['HLc'])):.5f} | {same_digit_share(keyed(W2['LOS1'])):.5f} | {same_digit_share(keyed(W2['PAIRinf'])):.5f} |")
print()
for w, W in P21.items():
    b = read_counts(f"{X21}/data/blind_{w}.txt")[-1]
    for q, W3 in W["T"].items():
        dD, n = delta(b["T"][int(q)], int(q), 3)
        s = len(units(int(q))) ** 1.5 / math.sqrt(n)
        print(f"| {w} | {q} | {s:.1e} | {rms(keyed(W3['LOS1']), dD):.2e} | {rms(keyed(W3['TS113']), dD):.2e} | {rms(keyed(W3['TC']), dD):.2e} |")
