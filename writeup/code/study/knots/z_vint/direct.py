# Direct computation: S^(z)_k = sum_{j in [x1,x2), j = 1 mod 4, (j, P_z) = 1} (j/k) for odd squarefree k in bands of r = k/xc.
# V_z = (P/M_z)^2 E[S^2]/P - P/M_z  (mf.py normalisation; z = 2 means no sieve: V^int).
# argv: x1 x2 tag stride  (stride: take every stride-th k per band)
import numpy as np, math, sys, json, time
from common import *
x1, x2, tag, stride = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], int(sys.argv[4])
bands = [(0.9, 1.1), (1.2, 2.0), (4.0, 5.5)]
zs = [2, 3, 5, 7, 11, 13]
xc, js = cell(x1, x2)
from sympy import primerange
P = sum(1 for p in primerange(x1, x2) if p % 4 == 1)
masks = {z: sieve_mask(js, z) for z in zs}
Mz = {z: int(masks[z].sum()) for z in zs}
kmax = int(5.5 * xc) + 2
spf = spf_sieve(kmax)
out = {"x1": x1, "x2": x2, "xc": xc, "P": P, "Mz": Mz, "bands": {}}
t0 = time.time()
for (a, b) in bands:
    ks = odd_squarefree(int(a * xc), int(b * xc), spf)
    for cls in (1, 3):
        kk = ks[ks % 4 == cls][::stride]
        S = np.zeros((len(kk), len(zs)))
        for i, k in enumerate(kk):
            v = jacobi_col(k, js, spf).astype(np.int64)
            for a_, z in enumerate(zs): S[i, a_] = v[masks[z]].sum()
        res = {}
        for a_, z in enumerate(zs):
            A = S[:, a_] * (P / Mz[z]); V = (A ** 2 - P ** 2 / Mz[z]) / P
            res[z] = (float(V.mean()), float(V.std() / math.sqrt(len(kk))))
        # also the raw normalisation: E[S^2]/M - 1
        raw = {z: float((S[:, a_] ** 2).mean() / Mz[z] - 1) for a_, z in enumerate(zs)}
        out["bands"][f"{a}-{b}|{cls}"] = {"nk": len(kk), "V": res, "raw": raw}
        np.savez_compressed(f"S_{tag}_{a}-{b}_{cls}.npz", ks=kk, S=S, zs=np.array(zs))
        print(f"[{tag}] band [{a},{b}] class {cls}: {len(kk)} k  " + "  ".join(f"V{z}={res[z][0]:+.4f}±{res[z][1]:.4f}" for z in zs), f"  t={time.time()-t0:.0f}s", flush=True)
json.dump(out, open(f"direct_{tag}.json", "w"), indent=1)
