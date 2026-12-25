"""Compare fresh exact-hull data with the model (registered clauses P1-P10). Also model density at 0 vs 1/c'."""
import json, sys
from math import log
import numpy as np, gmpy2
rho_m = np.load("model_rho.npy")
mod = json.load(open("model_output.json"))
def ks(a, b):
    a = np.sort(a); b = np.sort(b); allv = np.concatenate([a, b])
    Fa = np.searchsorted(a, allv, side="right") / len(a); Fb = np.searchsorted(b, allv, side="right") / len(b)
    return float(np.abs(Fa - Fb).max())
res = {}
for x0 in [70000000000, 300000000000, 100000000, 1000000000, 10000000000, 100000000000]:
    d = np.load(f"verts_{x0}.npz"); a, r, g = d["a"], d["r"], d["g"]
    p = int(gmpy2.next_prime(x0)); p13 = p ** (1 / 3); A = int(a[-1]); z = int(a[0]) - 1
    rn = r[1:-1] / p13; V = len(rn)
    hist, _ = np.histogram(rn, bins=20, range=(0, 2.2)); hf = hist / V
    out = dict(p=p, V=V, cprime=V / (p13 * log(A / z)), mean=float(rn.mean()), median=float(np.median(rn)),
               q90=float(np.quantile(rn, .9)), q99=float(np.quantile(rn, .99)), max=float(rn.max()),
               pts_per_edge=float(g.mean() + 1), frac2=float((g == 1).mean()), ks_model=ks(rn, rho_m),
               hist4=hf[:4].round(4).tolist(), hist4_over_model=(hf[:4] / np.array(mod["hist"][:4])).round(3).tolist())
    if x0 in (70000000000, 300000000000):
        P = [0.62 <= out["cprime"] <= 0.74, 0.388 <= out["mean"] <= 0.448, 0.350 <= out["median"] <= 0.410,
             0.788 <= out["q90"] <= 0.868, 1.015 <= out["q99"] <= 1.115, 1.12 <= out["max"] <= 1.24,
             4.5 <= out["pts_per_edge"] <= 5.3, 0.545 <= out["frac2"] <= 0.605, out["ks_model"] < 0.05,
             all(0.75 <= v <= 1.25 for v in out["hist4_over_model"][1:])]
        out["registered"] = [int(v) for v in P]; out["passed"] = sum(P)
    res[str(x0)] = out
# model density at 0 (fine bins) vs 1/c'
for t in (0.01, 0.02, 0.05):
    res[f"model_density_below_{t}"] = float((rho_m < t).mean() / t)
res["one_over_cprime_model"] = 1 / mod["cprime"]
print(json.dumps(res, indent=1))
