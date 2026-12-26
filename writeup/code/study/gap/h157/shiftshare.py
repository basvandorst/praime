# gapH157: how much of g_v depends on the shift s_v (arithmetic half) vs the s-average (smooth half); sample of directions at 1e8 and 1e10.
import sys, math, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); CP = 0.692543094; NS = 24
tab = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Q, Pp, Nn, S, F, M, kap = (tab[k] for k in ("Q","Pp","Nn","S","F","M","kap"))
lam = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
rng = np.random.default_rng(7)
# stratified sample: 25 directions per lambda bin
idx = []
for lo, hi in ((0,0.1),(0.1,0.5),(0.5,1),(1,2),(2,4),(4,8)):
    w = np.where((lam>=lo)&(lam<hi))[0]
    if len(w): idx += list(rng.choice(w, size=min(25, len(w)), replace=False))
idx = np.array(idx)
res = []
for i in idx:
    l, n, s0 = float(lam[i]), int(Nn[i]), float(S[i])
    f0, m0 = profiles(l, s0, n); g0 = (f0 - CP*(l/2)**(1/3)*m0); g0 -= g0.mean()
    gs = []
    for k in range(NS):
        f, m = profiles(l, (k+0.5)/NS, n); g = f - CP*(l/2)**(1/3)*m; g -= g.mean(); gs.append(g)
    gbar = np.mean(gs, 0)
    res.append(dict(q=int(Q[i]), p=int(Pp[i]), lam=l, sup_g=float(np.abs(g0).max()), sup_gbar=float(np.abs(gbar).max()), sup_diff=float(np.abs(g0-gbar).max()),
                    l2_g=float((g0**2).mean()), l2_diff=float(((g0-gbar)**2).mean()), spread=float(np.mean([((g-gbar)**2).mean() for g in gs]))))
    print(f"q={res[-1]['q']:4d} p'={res[-1]['p']:5d} lam={l:7.3f} sup g {res[-1]['sup_g']:.3f} sup gbar {res[-1]['sup_gbar']:.3f} sup(g-gbar) {res[-1]['sup_diff']:.3f}  l2 ratio diff/g {res[-1]['l2_diff']/max(res[-1]['l2_g'],1e-12):.3f}", flush=True)
for lo, hi in ((0,0.1),(0.1,0.5),(0.5,1),(1,2),(2,4),(4,8)):
    r = [x for x in res if lo <= x['lam'] < hi]
    if r: print(f"lambda [{lo},{hi}): n={len(r)} mean sup(g-gbar)/sup g = {np.mean([x['sup_diff']/x['sup_g'] for x in r]):.3f}; sum sup diff / sum sup g = {sum(x['sup_diff'] for x in r)/sum(x['sup_g'] for x in r):.3f}; l2 share arithmetic = {sum(x['l2_diff'] for x in r)/sum(x['l2_g'] for x in r):.3f}; s-spread/l2 = {sum(x['spread'] for x in r)/sum(x['l2_g'] for x in r):.3f}")
json.dump(res, open(f"shiftshare_{Y0}.json","w"))
