import numpy as np
d = np.load("colsums.npz")
ks, S, Ng, xc = d["ks"], d["S"].astype(np.float64), d["Ng"], float(d["xc"])
primes = d["primes"]
G, K = S.shape
N = Ng.sum()
# P_k: primes dividing k (k >= p possible)
Pk = np.full(K, N, dtype=np.float64)
for p in primes:
    Pk[ks % int(p) == 0] -= 1
r = ks / xc
lb = np.log2(r)
nb = 24
edges = np.arange(np.floor(lb.min() * nb), np.ceil(lb.max() * nb) + 1) / nb
bidx = np.digitize(lb, edges) - 1
nbins = len(edges) - 1
centers = (edges[:-1] + edges[1:]) / 2
rng = np.random.default_rng(7)
B = 200
W = rng.multinomial(G, np.ones(G) / G, size=B).astype(np.float64)  # resample groups
W = np.vstack([np.ones((1, G)), W])
out = {}
for cls in (1, 3):
    m = (ks % 4 == cls)
    bi = bidx[m]; Sm = S[:, m]; Pm = Pk[m]
    cnt = np.bincount(bi, minlength=nbins)
    V = np.zeros((B + 1, nbins))
    Nf = Ng.astype(np.float64)
    for b in range(B + 1):
        w = W[b]
        Sb = w @ Sm
        if b == 0:
            stat = (Sb ** 2 - Pm) / Pm
        else:
            stat = (Sb ** 2 - (w ** 2 @ Nf)) / (w @ Nf)
        V[b] = np.bincount(bi, weights=stat, minlength=nbins) / np.maximum(cnt, 1)
    out[cls] = (V, cnt)
    np.save(f"V_mod{cls}.npy", V)
rats = [(1,1),(1,2),(2,1),(1,3),(3,1),(2,3),(3,2),(1,4),(4,1),(2,5),(5,2),(3,4),(4,3)]
print("bins", nbins, "r range", r.min(), r.max())
print("rational  a/b   | k=1mod4: E  s.e.  (V_bin)  | k=3mod4: E  s.e.  (V_bin)")
res = {}
for a, b in rats:
    rho = a / b
    j = np.searchsorted(edges, np.log2(rho)) - 1
    nbrs = [j + o for o in (-5, -4, -3, 3, 4, 5) if 0 <= j + o < nbins]
    line = f"{a}/{b:<4}"
    for cls in (1, 3):
        V, cnt = out[cls]
        E = V[:, j] - V[:, nbrs].mean(axis=1)
        se = E[1:].std()
        line += f" | {E[0]:+.4f} {se:.4f} ({V[0,j]:+.4f}, n={cnt[j]})"
        res[(a, b, cls)] = (E[0], se, V[0, j])
    print(line)
np.save("edges.npy", edges)
# full fine profile for the record
for cls in (1, 3):
    V, cnt = out[cls]
    se = V[1:].std(axis=0)
    with open(f"profile_mod{cls}.txt", "w") as f:
        for i in range(nbins):
            f.write(f"{2**centers[i]:.4f} {V[0,i]:+.5f} {se[i]:.5f} {cnt[i]}\n")
