# Pool the class-3 far-band excess (measured - predicted) over the four new cells and the four earlier ones.
import json, math, numpy as np
cells = {"c18": "[1800000,2000000)", "c22": "[2200000,2400000)", "c27": "[2700000,2900000)", "c29": "[2900000,3100000)"}
earlier = [(0.014, 0.023), (0.007, 0.024), (0.037, 0.019), (0.019, 0.011)]  # loop 177 addendum: A, B, E, [1.3e6,1.5e6)
rows = []
for tag, name in cells.items():
    p = json.load(open(f"pred_{tag}.json")); m = json.load(open(f"meas_{tag}.json"))
    ex = m["wide_A"]["Vmeas"] - p["wide_A"]["Vpred"]; se = m["wide_A"]["se_jk"]
    rows.append((tag, name, p["wide_A"]["Vpred"], m["wide_A"]["Vmeas"], se, ex))
    print(f"{tag} {name}: V3_pred {p['wide_A']['Vpred']:+.4f}  V3_meas {m['wide_A']['Vmeas']:+.4f} +- {se:.4f}  excess {ex:+.4f}")
    for b in ("25", "26", "27"):
        print(f"   bin{b}: pred {p['bins'][b]['Vpred']:+.4f} meas {m['bins'][b]['Vmeas']:+.4f} +- {m['bins'][b]['se_jk']:.4f}")
def pool(lst):
    w = np.array([1 / s**2 for _, s in lst]); v = np.array([e for e, _ in lst])
    return float((w * v).sum() / w.sum()), float(1 / math.sqrt(w.sum()))
new = [(r[5], r[4]) for r in rows]
pn = pool(new); pa = pool(new + earlier)
print(f"\npooled new four: {pn[0]:+.4f} +- {pn[1]:.4f}")
print(f"pooled all eight: {pa[0]:+.4f} +- {pa[1]:.4f}  ({pa[0]/pa[1]:.1f} s.e.)")
verdict = "NOISE (within +-0.014)" if abs(pa[0]) <= 0.014 else ("STRUCTURE (> +0.014)" if pa[0] > 0.014 else "below -0.014 (neither branch)")
print("verdict:", verdict)
json.dump({"rows": rows, "pooled_new": pn, "pooled_all": pa, "verdict": verdict}, open("pool.json", "w"), indent=1)
