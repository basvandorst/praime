# Verdicts on the fresh cell: merges the two measurement halves (mm_X1.json, mm_X2.json), compares with PREDICTION (pred.json).
import json, math, sys
pred = json.load(open("pred.json")); h1 = json.load(open(sys.argv[1])); h2 = json.load(open(sys.argv[2]))
def merge(a, b):   # equal nk halves: mean of means, se = sqrt(se1^2+se2^2)/2
    return [(a[0] + b[0]) / 2, math.sqrt(a[1] ** 2 + b[1] ** 2) / 2]
out = {"V1": merge(h1["V1"], h2["V1"]), "G": merge(h1["G"], h2["G"]), "sets": {}}
for s in ("24_400", "64_800"):
    o = {}
    for key in ("EM2", "chiM", "parsev_maj", "parsev_maj_pnt", "nmaj", "nmin", "mm_raw", "single_net", "pair", "EN2", "parsev_min", "sq", "rest", "MM"):
        o[key] = merge(h1["sets"][s][key], h2["sets"][s][key])
    out["sets"][s] = o
xc = h1["xc"]; P = h1["P"]
print(f"fresh cell {h1['cell']} P={P} nk={h1['nk']+h2['nk']}: V_1 = {out['V1'][0]:+.4f} ± {out['V1'][1]:.4f}; G = {out['G'][0]:.4f} ± {out['G'][1]:.4f} (pred band {pred['G_band']})")
res = []
def clause(name, val, lo, hi, se=None):
    ok = lo <= val <= hi; res.append(ok); print(f"  [{'PASS' if ok else 'FAIL'}] {name}: {val:+.4f}" + (f" ± {se:.4f}" if se else "") + f"  band [{lo:+.4f}, {hi:+.4f}]")
clause("G", out["G"][0], *pred["G_band"], out["G"][1])
for s in ("24_400", "64_800"):
    o = out["sets"][s]; p = pred["sets"][s]
    print(f" (V,T) = {s}: measured 2#maj/k = {2*o['nmaj'][0]/xc:.5f} (pred {p['two_nmaj_over_k']:.5f})")
    clause(f"{s} square-ratio pair sum", o["sq"][0], -0.003, 0.003, o["sq"][1])
    clause(f"{s} E[(p/k)M_p]", o["chiM"][0], *p["chiM_band"], None)
    clause(f"{s} E[M_p^2]", o["EM2"][0], *p["EM2_band"], None)
    clause(f"{s} Parseval of the arcs", o["parsev_maj"][0], *p["pi_maj_band"], o["parsev_maj"][1])
    clause(f"{s} single-prime net of minor-minor", o["single_net"][0], *p["single_net_band"], o["single_net"][1])
    clause(f"{s} prime-pair part of minor-minor (sign and band)", o["pair"][0], *p["pair_band"], o["pair"][1])
    clause(f"{s} mm_raw", o["mm_raw"][0], p["mm_raw"][0] - max(p["mm_raw"][1], 2 * o["mm_raw"][1]), p["mm_raw"][0] + max(p["mm_raw"][1], 2 * o["mm_raw"][1]), o["mm_raw"][1])
    print(f"    identity check: single_net + pair = {o['single_net'][0]+o['pair'][0]:+.4f} vs mm_raw {o['mm_raw'][0]:+.4f}; E[N^2] = {o['EN2'][0]:.4f}, Pi_min = {o['parsev_min'][0]:.4f}, MM = {o['MM'][0]:+.4f} ± {o['MM'][1]:.4f}")
print(f"tally {sum(res)}/{len(res)}")
json.dump(out, open("meas_fresh.json", "w"), indent=1)
