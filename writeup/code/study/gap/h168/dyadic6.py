# gapH168 (loops 1048-1049): sixth moment of Q_full over a dyadic block: sub-windows Y_i = Y0 2^(i/nw), tables per sub-window.
# usage: python3 dyadic6.py Y0 nw nY seed
import sys, math, time, json, numpy as np
from common import *
Y0 = int(float(sys.argv[1])); nw = int(sys.argv[2]); nY = int(sys.argv[3]); seed = int(sys.argv[4]); H = 100.0
CP = 0.692543094
rng = np.random.default_rng(seed); t0 = time.time()
allQ = []; allQc = []; per = []
for i in range(nw):
    Yi = int(Y0 * 2 ** (i / nw))
    Qd, Pp, Nn, S, n_max = directions(Yi); phi0, lam0 = phases(Yi, Nn)
    F, M = profile_tables(lam0, S, Nn); kap = CP * (lam0 / 2) ** (1 / 3)
    D = len(Qd); idx = {(int(q), int(p)): k for k, (q, p) in enumerate(zip(Qd, Pp))}
    T = Yi ** (1 / 6); ell = (0.5 - BETA) * math.log(Yi)
    HY = int(2 * math.sqrt(Yi) * H); Ys = np.sort(Yi + rng.integers(0, HY, nY))
    V = np.zeros(nY); R = np.zeros(nY); W = np.zeros(nY); mu = np.zeros(nY)
    for it, Y in enumerate(Ys):
        Y = int(Y); hull, edges = hull_edges(Y); V[it] = len(hull)
        mu[it] = CP * Y ** (1 / 3) * (0.5 - BETA) * math.log(Y)
        for (q, p, k, xm) in edges:
            n = q * p; lam = 2 * n ** 1.5 / math.sqrt(Y + 1)
            W[it] += 1 - CP * (lam / 2) ** (1 / 3) * (k - 1)
        phi, lam = phases(Y, Nn)
        R[it] = (interp_rows(F, phi) - kap * interp_rows(M, phi)).sum()
    Qf = V - mu - R - (1 - CP)
    allQ.append(Qf); allQc.append(Qf - Qf.mean())
    u = (Qf - Qf.mean()) / Qf.std(ddof=1)
    row = dict(i=i, Yi=Yi, D=D, T=T, ell=ell, meanQ=float(Qf.mean()), sdQ=float(Qf.std(ddof=1)), var_T2ell=float(Qf.var(ddof=1) / (T * T * ell)),
               kurt=float((u ** 4).mean()), m6=float((u ** 6).mean()), maxabs=float(np.abs(u).max()), sdV=float(V.std(ddof=1)), sdR=float(R.std(ddof=1)),
               ident_mean=float((V - mu - (W + 1 - CP)).mean()), ident_sd=float((V - mu - (W + 1 - CP)).std(ddof=1)))
    per.append(row); print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in row.items()}), round(time.time() - t0), "s", flush=True)
def stats(Q):
    u = (Q - Q.mean()) / Q.std(ddof=1)
    return dict(n=len(Q), sd=float(Q.std(ddof=1)), kurt=float((u ** 4).mean()), m6=float((u ** 6).mean()), maxabs=float(np.abs(u).max()),
                n_gt3=int((np.abs(u) > 3).sum()), n_gt35=int((np.abs(u) > 3.5).sum()), skew=float((u ** 3).mean()))
pooled_c = stats(np.concatenate(allQc)); pooled_raw = stats(np.concatenate(allQ))
out = dict(Y0=Y0, nw=nw, nY=nY, seed=seed, per_window=per, pooled_centred=pooled_c, pooled_raw=pooled_raw)
print("pooled centred", json.dumps({k: round(v, 4) if isinstance(v, float) else v for k, v in pooled_c.items()}))
print("pooled raw    ", json.dumps({k: round(v, 4) if isinstance(v, float) else v for k, v in pooled_raw.items()}))
json.dump(out, open(f"dyadic6_{Y0}.json", "w"), indent=1); print("done", round(time.time() - t0), "s")
