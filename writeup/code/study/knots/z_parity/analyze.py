# Band profile split by k mod 4, prime bootstrap (correct resample baselines), plus window pair terms per class.
import numpy as np, math, json
d = np.load("colsums.npz")
ks, S, Ng, xc = d["ks"], d["S"].astype(np.float64), d["Ng"], float(d["xc"])
primes = d["primes"]; G, K = S.shape; N = int(Ng.sum()); Nf = Ng.astype(float)
Pk = np.full(K, float(N))
for p in primes: Pk[ks % int(p) == 0] -= 1
r = ks / xc
bands = [(0.31, 0.36), (0.6, 0.72), (0.9, 1.1), (1.2, 2.0), (4.0, 5.5), (7.0, 9.0)]
rng = np.random.default_rng(7); B = 200
W = np.vstack([np.ones((1, G)), rng.multinomial(G, np.ones(G) / G, size=B).astype(float)])
def stat(w, Sm, Pm):
    Sb = w @ Sm
    if np.all(w == 1): return (Sb ** 2 - Pm) / Pm
    return (Sb ** 2 - (w ** 2 @ Nf) * Pm / N) / (w @ Nf * Pm / N)
res = {}
for (lo, hi) in bands:
    m = (r >= lo) & (r < hi)
    out = {}
    for cls in (1, 3):
        mm = m & (ks % 4 == cls)
        V = np.array([stat(W[b], S[:, mm], Pk[mm]).mean() for b in range(B + 1)])
        out[cls] = V
    D = out[1] - out[3]
    res[f"{lo}-{hi}"] = dict(V1=out[1][0], V1se=out[1][1:].std(), V3=out[3][0], V3se=out[3][1:].std(),
                             D=D[0], Dse=D[1:].std(), n1=int((m & (ks % 4 == 1)).sum()), n3=int((m & (ks % 4 == 3)).sum()))
    print("band [%g,%g): V1 %+.4f ± %.4f  V3 %+.4f ± %.4f  diff %+.4f ± %.4f (%.1f se)" % (lo, hi, out[1][0], out[1][1:].std(), out[3][0], out[3][1:].std(), D[0], D[1:].std(), D[0] / D[1:].std()))
# window pair terms per class in kernel units (per-pair mean * xc, Den over all odd sqfree k in range)
Phi = lambda x: x ** 4 * np.exp(-x * x / 2)
wk = np.where(r <= 6, 1.0, 10.0)  # subsample weights beyond 6 xc
for lam in (0.5, 1, 2, 4):
    M = lam * xc; ph = Phi(ks / M) * wk; Den = ph.sum()
    out = {}
    for cls in (1, 3):
        mm = (ks % 4 == cls)
        vals = []
        for b in range(B + 1):
            w = W[b]; Sb = w @ S[:, mm]
            base = Pk[mm] if b == 0 else (w ** 2 @ Nf) * Pk[mm] / N
            Pw = N if b == 0 else (w @ Nf)
            pair = ((Sb ** 2 - base) * ph[mm]).sum() / Den   # sum over pairs p != p' of E_k[(pp'/k)] weighted
            vals.append(pair / (Pw * (Pw - 1)) * xc)        # per-pair mean * xc = kernel units
        out[cls] = np.array(vals)
    D = out[1] - out[3]
    res[f"lam{lam}"] = dict(pair1=out[1][0], pair1se=out[1][1:].std(), pair3=out[3][0], pair3se=out[3][1:].std(), D=D[0], Dse=D[1:].std())
    print("lam %g: pair1 %+.3f ± %.3f  pair3 %+.3f ± %.3f  twist(1-3) %+.3f ± %.3f  total %+.3f" % (lam, out[1][0], out[1][1:].std(), out[3][0], out[3][1:].std(), D[0], D[1:].std(), out[1][0] + out[3][0]))
json.dump(res, open("analysis.json", "w"), indent=1)
