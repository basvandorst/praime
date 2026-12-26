# gapH163: own check of the shift split g = gbar + (g - gbar) at Y = 1e8 (different seed, 40 directions per lambda bin, 16 shifts),
# weighted by the full-table trivial shares; plus total variation of the first Fourier coefficient of gbar along p' at fixed q.
import sys, math, json, numpy as np
sys.path.insert(0, '.')
from common import *
Y0 = 10**8; CP = 0.692543094; NS = 16
tab = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (tab[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
lam = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
G = F - kap[:, None] * M; G -= G.mean(1, keepdims=True); sup_all = np.abs(G).max(1)
bins = ((0, 0.1), (0.1, 0.5), (0.5, 1), (1, 2), (2, 4), (4, 8))
rng = np.random.default_rng(2026)
tot_w = sup_all[lam < 8].sum()
agg = 0.0; agg_l2 = 0.0; tot_l2 = (G[lam < 8] ** 2).mean(1).sum(); res = []
for lo, hi in bins:
    w = np.where((lam >= lo) & (lam < hi))[0]
    share = sup_all[w].sum() / tot_w
    idx = rng.choice(w, size=min(40, len(w)), replace=False)
    ratios = []; l2r = []
    for i in idx:
        l, n, s0 = float(lam[i]), int(Nn[i]), float(S[i])
        f0, m0 = profiles(l, s0, n); g0 = f0 - CP * (l / 2) ** (1/3) * m0; g0 -= g0.mean()
        gs = []
        for k in range(NS):
            f, m = profiles(l, (k + 0.5) / NS, n); g = f - CP * (l / 2) ** (1/3) * m; g -= g.mean(); gs.append(g)
        gbar = np.mean(gs, 0)
        ratios.append((np.abs(g0 - gbar).max(), np.abs(g0).max())); l2r.append((((g0 - gbar) ** 2).mean(), (g0 ** 2).mean()))
    rs = sum(a for a, b in ratios) / sum(b for a, b in ratios); rl = sum(a for a, b in l2r) / sum(b for a, b in l2r)
    agg += share * rs; agg_l2 += ((G[w] ** 2).mean(1).sum() / tot_l2) * rl
    res.append(dict(lo=lo, hi=hi, share_sup=float(share), ratio_sup=float(rs), ratio_l2=float(rl), n=len(idx)))
    print(f"lambda [{lo},{hi}): share of trivial {share:.3f}; sum sup|g-gbar|/sum sup|g| = {rs:.3f}; l2 share = {rl:.3f} (n={len(idx)})")
print(f"weighted arithmetic share of the trivial bound: {agg:.4f}; of the variance: {agg_l2:.4f}")
# total variation along p' of the first Fourier coefficient of gbar(lambda(n), n) for fixed q
tv = {}
for q in (3, 7, 15):
    w = np.where(Q == q)[0]
    if len(w) < 4: continue
    w = w[np.argsort(Pp[w])]
    c1 = []
    phis = (np.arange(NPHI) + 0.5) / NPHI
    for i in w:
        l, n = float(lam[i]), int(Nn[i]); gs = []
        for k in range(8):
            f, m = profiles(l, (k + 0.5) / 8, n); g = f - CP * (l / 2) ** (1/3) * m; gs.append(g - g.mean())
        gbar = np.mean(gs, 0)
        c1.append(abs((gbar * np.exp(-2j * np.pi * phis)).mean()))
    c1 = np.array(c1)
    tv[q] = dict(npts=len(c1), sup=float(c1.max()), TV=float(np.abs(np.diff(c1)).sum()), TV_over_sup=float(np.abs(np.diff(c1)).sum() / c1.max()))
    print(f"q={q}: {len(c1)} p' values, sup|c1| = {c1.max():.4f}, total variation along p' = {tv[q]['TV']:.4f} = {tv[q]['TV_over_sup']:.2f} sup")
json.dump(dict(bins=res, weighted_sup_share=agg, weighted_l2_share=agg_l2, tv=tv), open('ref_split.json', 'w'), indent=1)
