#!/usr/bin/env python3
"""gapH132 (loop 866): analysis of the square profiles against the registered predictions.
For each scale: mean over squares of V(m^2+j) - baseline_m (baseline: 150 <= |j| <= 300), its s.e.; the value at j=0 in units of T;
per-octave deficit at j=0; top-interval deficit; dip core width; correlation of the measured mean profile with the model profile
(frozen_model.predict) and with its j-derivative."""
import sys, json, math
import numpy as np
sys.argv = [sys.argv[0]]
from frozen_model import predict

def analyse(fn, label, model_g=None, model_r=1, jwin=(150, 300)):
    res = json.load(open(fn))
    js = np.array(res[0]["js"]); n = len(res)
    V = np.array([r["V"] for r in res], float)
    base_mask = (np.abs(js) >= jwin[0]) & (np.abs(js) <= jwin[1])
    base = V[:, base_mask].mean(1, keepdims=True)
    D = V - base
    mean = D.mean(0); se = D.std(0, ddof=1) / math.sqrt(n)
    i0 = list(js).index(0)
    Y = res[0]["Y"]; T = Y ** (1 / 6); z = res[0]["z"]
    out = dict(label=label, n=n, Y=Y, T=T, d0=float(mean[i0]), se0=float(se[i0]), d0_over_T=float(mean[i0] / T))
    # per-octave
    if "octs" in res[0]:
        K = min(r["K"] for r in res)
        O = np.array([[o[:K] for o in r["octs"]] for r in res], float)  # (n, nj, K)
        Ob = O[:, base_mask, :].mean(1, keepdims=True)
        OD = (O - Ob).mean(0)  # (nj, K)
        out["octave_deficit_j0"] = [float(v) for v in OD[i0]]
        out["octave_se_j0"] = [float(v) for v in ((O - Ob)[:, i0, :].std(0, ddof=1) / math.sqrt(n))]
        Tp = np.array([r["tops"] for r in res], float)
        Tb = Tp[:, base_mask].mean(1, keepdims=True)
        out["top_deficit_j0"] = float((Tp - Tb).mean(0)[i0]); out["top_se_j0"] = float((Tp - Tb)[:, i0].std(ddof=1) / math.sqrt(n))
        out["top_expected_vertices"] = float(Tp[:, base_mask].mean())
    # core width: first |j| where mean profile returns to half the dip (both sides)
    half = mean[i0] / 2
    w = []
    for side in (1, -1):
        k = i0
        while 0 <= k < len(js) and (mean[k] < half if mean[i0] < 0 else mean[k] > half): k += side
        w.append(abs(js[k]) if 0 <= k < len(js) else None)
    out["half_width"] = [None if v is None else int(v) for v in w]; out["Y13"] = Y ** (1 / 3)
    # model profile
    if model_g is not None:
        rows, tot, _, _ = predict(model_g, model_r, [int(j) for j in js])
        M = np.array([tot[int(j)] for j in js])
        M = M - M[base_mask].mean()
        dM = np.gradient(M, js)
        out["model_d0"] = float(M[i0] + 0)  # centred model value at j=0
        out["model_d0_raw"] = float(tot[0])
        out["corr_model"] = float(np.corrcoef(mean, M)[0, 1])
        out["corr_dmodel"] = float(np.corrcoef(mean, dM)[0, 1])
        out["model_profile"] = [float(v) for v in M]
    out["js"] = [int(j) for j in js]; out["mean_profile"] = [float(v) for v in mean]; out["se_profile"] = [float(v) for v in se]
    return out

if __name__ == "__main__":
    runs = [("prof_1e6.json", "1e6", 1050), ("prof_1e7.json", "1e7", 3182), ("prof_1e8b.json", "1e8", 10020), ("prof_1e9.json", "1e9", 31627)]
    allout = []
    for fn, lab, g in runs:
        try:
            o = analyse(fn, lab, model_g=g)
        except FileNotFoundError:
            continue
        allout.append(o)
        print(f"{lab}: n={o['n']} d0={o['d0']:.2f}+-{o['se0']:.2f} = {o['d0_over_T']:.3f} T; model in-phase d0={o['model_d0_raw']:.2f}; "
              f"corr(meas, model)={o['corr_model']:.2f} corr(meas, d/dj model)={o['corr_dmodel']:.2f}; half-width {o['half_width']} (Y^(1/3)={o['Y13']:.0f})")
        if "octave_deficit_j0" in o:
            print("   per-octave deficit at j=0:", [round(v, 2) for v in o["octave_deficit_j0"]], "se", [round(v, 2) for v in o["octave_se_j0"]])
            print(f"   top interval [A-3sqrtA, A]: deficit {o['top_deficit_j0']:.2f}+-{o['top_se_j0']:.2f} of {o['top_expected_vertices']:.1f} expected")
    for r, fn in ((2, "gsq_2.json"), (3, "gsq_3.json"), (11, "gsq_11.json")):
        try:
            o = analyse(fn, f"r={r}")
        except FileNotFoundError:
            continue
        allout.append(o)
        print(f"r={r}: n={o['n']} d0={o['d0']:.2f}+-{o['se0']:.2f} = {o['d0_over_T']:.3f} T")
    json.dump(allout, open("analysis.json", "w"))
