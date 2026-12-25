#!/usr/bin/env python3
"""gapH130 analysis of incr_*.json: predictions P1-P7, autocorrelation, memory, sign predictability."""
import sys, json, math
import numpy as np
from collections import Counter

d = json.load(open(sys.argv[1]))
Y0, z, A = d["Y0"], d["z"], d["A"]
V = np.array(d["V"], float); hits = d["hits"]; per = d["per_int"]
out = {"Y0": Y0, "z": z, "A": A, "nY": d["nY"]}
nh = np.array([p[1] for p in per]); dV = np.array([p[2] for p in per], float)
out["P1_hits_per_int"] = (float(nh.mean()), math.log(A / z))
ch = np.array([h[2] for h in hits]); wasv = np.array([h[3] for h in hits]); hx = np.array([h[1] for h in hits])
out["P2_change_dist"] = {int(k): int(v) for k, v in sorted(Counter(ch.tolist()).items())}
out["P2_frac_zero"] = float((ch == 0).mean()); out["P2_frac_in_pm1"] = float((np.abs(ch) <= 1).mean())
out["P3_mean_change_per_hit"] = (float(ch.mean()), float(ch.std() / math.sqrt(len(ch))))
out["P4_mean_change_vertex_hits"] = (float(ch[wasv == 1].mean()), int((wasv == 1).sum()))
out["P4_mean_change_nonvertex_hits"] = (float(ch[wasv == 0].mean()), int((wasv == 0).sum()))
out["P4_dist_vertex"] = {int(k): int(v) for k, v in sorted(Counter(ch[wasv == 1].tolist()).items())}
out["P4_dist_nonvertex"] = {int(k): int(v) for k, v in sorted(Counter(ch[wasv == 0].tolist()).items())}
# per x-octave
octs = {}
for lo in [z * 2 ** k for k in range(0, 8)]:
    hi = lo * 2
    sel = (hx > lo) & (hx <= hi)
    if sel.sum() > 20:
        octs[f"({lo},{hi}]"] = dict(n=int(sel.sum()), mean=float(ch[sel].mean()), frac0=float((ch[sel] == 0).mean()),
                                    frac_vertex=float(wasv[sel].mean()))
out["per_octave"] = octs
# increments
out["P6_var_increment"] = float(dV.var()); out["mean_increment"] = float(dV.mean())
dc = dV - dV.mean()
ac = [float((dc[:-k] * dc[k:]).mean() / dc.var()) for k in range(1, 101)]
out["P5_autocorr_1_10"] = ac[:10]; out["P5_sum_ac_1_100"] = float(sum(ac))
out["P5_sum_ac_1_10"] = float(sum(ac[:10]))
# variance of V(Y+L)-V(Y) vs L (random-walk test)
Ls = [1, 3, 10, 30, 100, 300, 1000]
out["var_VL_over_L"] = {L: float(np.var(V[L:] - V[:-L]) / L) for L in Ls if L < len(V) // 2}
# dV vs number of hits
out["dV_by_nhits"] = {int(k): (float(dV[nh == k].mean()), float(dV[nh == k].var()), int((nh == k).sum()))
                      for k in sorted(set(nh.tolist())) if (nh == k).sum() >= 5}
# memory: conditional mean of later nonzero changes near x given a change c at x
nz = [(h[0], h[1], h[2]) for h in hits if h[2] != 0]
nz_m = np.array([t[0] for t in nz]); nz_x = np.array([t[1] for t in nz]); nz_c = np.array([t[2] for t in nz], float)
mem = {}
for relw in [0.002, 0.01, 0.05]:
    for lagmax in [10, 100, 1000]:
        prods = []; cnt = 0
        for i in range(len(nz)):
            sel = (nz_m > nz_m[i]) & (nz_m <= nz_m[i] + lagmax) & (np.abs(nz_x - nz_x[i]) <= relw * nz_x[i])
            if sel.any():
                prods.append(nz_c[i] * nz_c[sel].mean()); cnt += int(sel.sum())
        if prods:
            mem[f"relw={relw},lag<={lagmax}"] = (float(np.mean(prods)), len(prods), cnt)
out["memory_c_times_later_c"] = mem
# sign predictability from residues
sgn = (nz_c > 0).astype(int)
def acc_from_residue(mod_off):
    # predict sign from parity class of m mod (x+off) bucketed into halves of [0, x+off)
    r = np.array([m % (x + mod_off) / (x + mod_off) for m, x in zip(nz_m, nz_x)])
    best = 0.5
    for thr in np.linspace(0.05, 0.95, 19):
        pred = (r < thr).astype(int)
        a = (pred == sgn).mean(); best = max(best, a, 1 - a)
    return float(best)
out["P7_sign_acc_from_m_mod_x+1"] = acc_from_residue(1)
out["P7_sign_acc_from_m_mod_x-1"] = acc_from_residue(-1)
out["P7_base_rate_positive"] = float(sgn.mean())
# sign vs was_vertex accuracy (structural predictor)
nzv = np.array([h[3] for h in hits if h[2] != 0])
out["sign_acc_from_wasvertex"] = float(max(((nzv == 0).astype(int) == sgn).mean(), ((nzv == 1).astype(int) == sgn).mean()))
json.dump(out, open(sys.argv[1].replace("incr_", "ana_"), "w"), indent=1)
for k, v in out.items():
    if k not in ("P5_autocorr_1_10",): print(k, v)
print("ac1-10", [round(a, 3) for a in ac[:10]])
