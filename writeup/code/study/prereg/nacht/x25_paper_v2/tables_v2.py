import json
R = json.load(open("/home/bas/tien-experimenten/nacht/x25_paper_v2/regen_rows.json"))
print("| window | L | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_HLc | E_HLc/sigma | E_LOS1/E_HLc |")
print("|---|---|---|---|---|---|---|---|---|---|")
for r in R:
    if r["rnd"] != "X20":
        continue
    m = "*" if r["q"] == 7 else ""
    print(f"| {r['w']} | {r['L']:.2f} | {r['q']} | {r['n']:.3e} | {r['sig']:.1e} | {r['E_new']:.2e}{m} | {r['E_pair']:.2e} | {r['E_hlc']:.2e} | {r['E_hlc']/r['sig']:.1f} | {r['E_new']/r['E_hlc']:.0f}{m} |")
print()
print("| window | q | pairs | sigma_cell | E_LOS1 | E_PAIRinf | E_HLc | E_HLc/sigma | E_LOS1/E_HLc |")
print("|---|---|---|---|---|---|---|---|---|")
for r in R:
    if r["rnd"] != "X21":
        continue
    m = "*" if r["q"] == 7 else ""
    print(f"| {r['w']} | {r['q']} | {r['n']:.3e} | {r['sig']:.1e} | {r['E_new']:.2e}{m} | {r['E_pair']:.2e} | {r['E_hlc']:.2e} | {r['E_hlc']/r['sig']:.2f} | {r['E_new']/r['E_hlc']:.0f}{m} |")
print()
print("| round | window | q | E_LOS1 v1 (X20 constants) | E_LOS1 v2 (fixed) | ratio to E_HLc v1 | v2 | wrong-sign cells v1 | v2 | pair-level share v1 | v2 |")
print("|---|---|---|---|---|---|---|---|---|---|---|")
for r in R:
    if r["q"] not in (7, 16):
        continue
    print(f"| {r['rnd']} | {r['w']} | {r['q']} | {r['E_old']:.2e} | {r['E_new']:.2e} | {r['E_old']/r['E_hlc']:.1f} | {r['E_new']/r['E_hlc']:.1f} | {r['ws_old']}/{r['cells']} | {r['ws_new']}/{r['cells']} | {r['sh_old']:.2f} | {r['sh_new']:.2f} |")
print()
print("| q | windows | E_LOS1 / E_(LOS1 + d1 term), range |")
print("|---|---|---|")
for q in (3, 4, 5, 7, 8, 9, 11, 16):
    v = [r["E_new"] / r["E_d1"] for r in R if r["q"] == q]
    print(f"| {q} | {len(v)} | {min(v):.2f} to {max(v):.2f} |")
