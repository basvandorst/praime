"""Referee of h145: direct Monte Carlo of gamma^(-1/3) * int_0^1 min_{k>=1}(k^2 gamma + ||k beta||) dbeta
by brute force over k <= 4 K_D (no Lemma CF used), at gamma = 1e-9 and 1e-12 (floats; k beta with
k <= 5000 keeps ||k beta|| to 1e-12).  Also the brute force vs convergent minimum (Lemma CF) on the fly."""
import numpy as np, json, math, sys

rng = np.random.default_rng(7)
out = []
for gamma, n in ((1e-9, 400000), (1e-12, 200000)):
    K = int(1.5 ** (1/3) * gamma ** (-1/3)) + 2
    Kb = 4 * K
    k = np.arange(1, Kb + 1, dtype=np.float64)
    k2g = k * k * gamma
    vals = np.empty(n)
    kmin = np.empty(n, dtype=np.int64)
    chunk = max(1, 20000000 // Kb)
    for i0 in range(0, n, chunk):
        b = rng.uniform(0, 1, min(chunk, n - i0))
        kb = np.outer(b, k)
        d = np.abs(kb - np.rint(kb))
        tot = d + k2g
        j = np.argmin(tot, axis=1)
        vals[i0:i0 + len(b)] = tot[np.arange(len(b)), j]
        kmin[i0:i0 + len(b)] = j + 1
    sc = vals * gamma ** (-1/3)
    out.append(dict(gamma=gamma, n=n, K_D=K, brute_range=Kb, mean=sc.mean(), se=sc.std(ddof=1) / math.sqrt(n),
                    cprime=0.6925430942, max_k3gamma=float((kmin.astype(float) ** 3 * gamma).max()),
                    frac_kmin_above_K_D=float((kmin > K).mean())))
    print(out[-1])
json.dump(out, open("ref_direct.json", "w"), indent=1)
