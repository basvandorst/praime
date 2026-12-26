#!/usr/bin/env python3
"""h203 analysis: one-sided lemma checks, N_x distribution, window statistics rho(H), L1 ratios, top-third share."""
import json, math, sys, statistics as st
import numpy as np

def rho(series, H):
    a = np.asarray(series, float); a = a - a.mean()
    if H >= len(a): return float('nan')
    cs = np.concatenate([[0], np.cumsum(a)])
    wm = (cs[H:] - cs[:-H]) / H
    return float(wm.var() / a.var())

def l1ratio(series, H):
    a = np.asarray(series, float); a = np.abs(a - a.mean())
    cs = np.concatenate([[0], np.cumsum(a)])
    wm = (cs[H:] - cs[:-H]) / H
    return float(wm.min() / a.mean()), float(np.percentile(wm, 10) / a.mean())

out = {}
for Y0 in [10**6, 10**7, 10**8, 10**9]:
    d = json.load(open(f"incr_{Y0}.json"))
    V = np.array(d["V"]); Vt = np.array(d["Vt"]); hits = d["hits"]; z, A, Xt = d["z"], d["A"], d["Xtop"]
    T3 = Y0 ** (1 / 3)
    ell = math.log(A / z); mu = 0.692543 * T3 * ell; mut = 0.692543 * T3 * math.log(A / Xt)
    # per-hit facts
    nnew = [h[4] for h in hits]; lost_other = sum(h[5] for h in hits)
    hist = {k: nnew.count(k) for k in sorted(set(nnew))}
    ch = [h[2] for h in hits]; chist = {k: ch.count(k) for k in sorted(set(ch))}
    # hits outside the top block: effect on V_top
    outside = [h for h in hits if h[1] <= Xt]
    bad_out = [h for h in outside if abs(h[3]) > 1]
    nonzero_out = [h for h in outside if h[3] != 0]
    far = [h for h in nonzero_out if Xt - h[1] > 2 * (Xt ** 1.5) / math.sqrt(Y0)]  # beyond two local edge lengths
    # per-integer increments
    dV = np.diff(V); dVt = np.diff(Vt)
    res = dict(z=z, A=A, Xtop=Xt, n=len(V), ell=round(ell, 4), mu=round(mu, 1), mu_top=round(mut, 1),
               meanV=round(V.mean(), 2), sdV=round(V.std(), 2), meanVt=round(Vt.mean(), 2), sdVt=round(Vt.std(), 2),
               var_share_top=round(Vt.var() / V.var(), 3), corr_top_rest=round(float(np.corrcoef(Vt, V - Vt)[0, 1]), 3),
               hits=len(hits), hits_per_int=round(len(hits) / (len(V) - 1), 3), lost_other=lost_other,
               new_hist=hist, change_hist=chist, maxN=max(nnew), viol=d["viol"], viol_top=d["viol_top"],
               outside_hits=len(outside), outside_abs_gt1=len(bad_out), outside_nonzero=len(nonzero_out), outside_far=len(far),
               min_dV_over_d=None, incr_var=round(float(dV.var()), 3), incr_var_top=round(float(dVt.var()), 3))
    # min of dV / d_band per integer (should be >= -1)
    per = {}
    for h in hits: per[h[0]] = per.get(h[0], 0) + 1
    ratios = [(V[m - Y0] - V[m - Y0 - 1]) / per[m] for m in per]
    res["min_dV_over_d"] = round(min(ratios), 3); res["max_dV_over_d"] = round(max(ratios), 3)
    res["n_dV_eq_minus_d"] = sum(1 for r in ratios if r == -1.0)
    Hs = {"Y^0.25": int(Y0 ** 0.25), "Y^0.30": int(Y0 ** 0.30), "0.35Y^1/3": int(0.35 * T3), "Y^1/3": int(T3), "2Y^1/3": int(2 * T3)}
    res["rho"] = {k: round(rho(V, H), 3) for k, H in Hs.items()}
    res["rho_top"] = {k: round(rho(Vt, H), 3) for k, H in Hs.items()}
    res["l1_min_p10"] = {k: tuple(round(v, 3) for v in l1ratio(V, H)) for k, H in Hs.items() if H < len(V)}
    res["l1_min_p10_top"] = {k: tuple(round(v, 3) for v in l1ratio(Vt, H)) for k, H in Hs.items() if H < len(V)}
    # random-walk ratios Var(V(Y+L)-V(Y))/L
    res["walk"] = {L: round(float(np.var(V[L:] - V[:-L]) / L), 2) for L in [1, 10, 100, 300, 1000] if L < len(V)}
    res["walk_top"] = {L: round(float(np.var(Vt[L:] - Vt[:-L]) / L), 2) for L in [1, 10, 100, 300, 1000] if L < len(V)}
    # moments of V - mean
    c = V - V.mean(); res["kurt"] = round(float((c**4).mean() / c.var()**2), 2); res["m6"] = round(float((c**6).mean() / c.var()**3), 1)
    out[str(Y0)] = res
    print(Y0, json.dumps(res))
json.dump(out, open("ana.json", "w"), indent=1)
