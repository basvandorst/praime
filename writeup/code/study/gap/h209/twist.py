#!/usr/bin/env python3
"""h209: the twist. Per narrow passage the exact phase is 2 sqrt(YL) - j*x_mid/k; this measures the
rational part t = (j*x_mid/k) mod 1 and its dependence on j at fixed k, over many Y.
Usage: twist.py Y0 NY X stride out.json"""
import sys, json, math
import numpy as np
Y0, NY, X, STRIDE, out = int(float(sys.argv[1])), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64); x2 = xs * xs; xf = xs.astype(np.float64)
W = int(1.145 * (Y0 / (X + 1) ** 3) ** (-1 / 3)) + 3
ks_f = np.arange(1, W + 1, dtype=np.float64)
T2, JJ, KK, XM, PH = [], [], [], [], []
for i in range(NY):
    Y = Y0 + i * STRIDE
    alpha = (Y % xs) / xf; beta = (Y % x2) / x2.astype(np.float64); gamma = Y / xf ** 3
    kb = np.outer(beta, ks_f)
    val = np.outer(gamma, ks_f * ks_f) + np.abs(kb - np.rint(kb))
    kmin = np.argmin(val, axis=1); mn = val[np.arange(len(xs)), kmin]
    k = (kmin + 1).astype(np.int64); a = 1.0 - mn
    nar = k > 0.44 * gamma ** (-1 / 6)
    kn = k[nar]; jn = np.rint(kn * beta[nar]).astype(np.int64) % kn
    nn = np.rint(Y / x2[nar].astype(np.float64) - jn / kn).astype(np.int64); xnar = xs[nar]
    if len(xnar) == 0: continue
    nr = np.ones(len(xnar), bool)
    nr[1:] = ((kn[1:]!=kn[:-1])|(nn[1:]!=nn[:-1])|(jn[1:]!=jn[:-1])|(np.diff(xnar)!=1))
    st = np.flatnonzero(nr); en = np.append(st[1:], len(xnar))
    x0 = xnar[st].astype(np.float64); x1 = xnar[en - 1].astype(np.float64)
    xmid = 0.5 * (x0 + x1); kk = kn[st].astype(np.float64); jj = jn[st].astype(np.float64)
    L = nn[st] + jn[st] / kn[st]
    xstar = math.sqrt(Y) / np.sqrt(L)
    T2.append((jj * xmid / kk) % 1.0); JJ.append(jj / kk); KK.append(kk); XM.append((xmid - xstar))
    PH.append((2.0 * np.sqrt(Y * L)) % 1.0)
t = np.concatenate(T2); jf = np.concatenate(JJ); kf = np.concatenate(KK)
xm = np.concatenate(XM); ph = np.concatenate(PH)
P = len(t)
def wsum(v, r=1):
    z = np.exp(2j * np.pi * r * v); return abs(z.sum())
res = dict(Y0=Y0, NY=NY, X=X, stride=STRIDE, P_total=P,
  twist_weyl=[round(wsum(t, r) / math.sqrt(P), 3) for r in (1, 2, 3, 4)],
  sqrtphase_weyl=[round(wsum(ph, r) / math.sqrt(P), 3) for r in (1, 2, 3, 4)],
  joint_weyl_t_minus_ph=[round(wsum(ph - t, r) / math.sqrt(P), 3) for r in (1, 2, 3, 4)],
  corr_t_jk=round(float(np.corrcoef(t, jf)[0, 1]), 4),
  corr_xm_jk=round(float(np.corrcoef(xm, jf)[0, 1]), 4),
  mean_t=round(float(t.mean()), 4), mean_abs_xm=round(float(np.abs(xm).mean()), 3),
  median_abs_xm=round(float(np.median(np.abs(xm))), 3),
  frac_xm_lt_1=round(float(np.mean(np.abs(xm) < 1)), 4),
  frac_xm_lt_half=round(float(np.mean(np.abs(xm) < 0.5)), 4))
# per-k: is the twist equidistributed in j at fixed k?
pk = {}
for kv in np.unique(kf):
    m = kf == kv
    if m.sum() >= 30:
        pk[int(kv)] = [int(m.sum()), round(wsum(t[m]) / math.sqrt(m.sum()), 3)]
res["per_k_twist_weyl"] = pk
res["per_k_median"] = round(float(np.median([v[1] for v in pk.values()])), 3) if pk else None
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
