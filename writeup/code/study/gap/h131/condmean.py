# gapH131 Task B1 / P1: per-direction conditional mean of E_v given phi_v at one Y, per lambda band, vs f_v and vs f_v(phi + 1/4).
# E_v = 1 iff (q, p') is an edge direction of the hull (end effects: at most a few directions, h120/h122).
import sys, math, json, numpy as np
from common import *
Y = int(float(sys.argv[1]))
Q, Pp, Nn, S, n_max = directions(Y)
hull, edges = hull_edges(Y)
eset = {(e[0], e[1]) for e in edges}
E = np.array([1.0 if (int(q), int(p)) in eset else 0.0 for q, p in zip(Q, Pp)])
phi, lam = phases(Y, Nn)
F, M = profile_tables(lam, S, Nn)
fv = interp_rows(F, phi); fq = interp_rows(F, (phi + 0.25) % 1.0)
bands = [0.5, 1, 2, 4, 8]; NBIN = 20
b = np.minimum((phi * NBIN).astype(int), NBIN - 1)
out = {}
print(f"Y={Y}: D={len(Q)} edges {len(edges)} edge directions hit {int(E.sum())}")
for lo, hi in zip(bands[:-1], bands[1:]):
    sel = (lam >= lo) & (lam < hi)
    emp = np.array([E[sel & (b == k)].mean() if (sel & (b == k)).any() else np.nan for k in range(NBIN)])
    mf = np.array([fv[sel & (b == k)].mean() if (sel & (b == k)).any() else np.nan for k in range(NBIN)])
    mq = np.array([fq[sel & (b == k)].mean() if (sel & (b == k)).any() else np.nan for k in range(NBIN)])
    cnt = np.array([(sel & (b == k)).sum() for k in range(NBIN)])
    rms_f = float(np.sqrt(np.nanmean((emp - mf) ** 2))); rms_q = float(np.sqrt(np.nanmean((emp - mq) ** 2)))
    out[f"[{lo},{hi})"] = dict(n_dirs=int(sel.sum()), rms_vs_f=rms_f, rms_vs_fshift=rms_q, emp=emp.tolist(), f=mf.tolist(), fshift=mq.tolist(), cnt=cnt.tolist())
    print(f"band [{lo},{hi}): {int(sel.sum())} directions (~{cnt.mean():.0f}/bin); rms(emp - f) = {rms_f:.3f}; rms(emp - f(phi+1/4)) = {rms_q:.3f}")
json.dump(out, open(f"condmean_{Y}.json", "w"), indent=1)
