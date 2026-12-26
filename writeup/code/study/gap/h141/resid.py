# gapH141: residual Q = (V - mu) - R after the response law (law kappa), random Y at one scale.
# usage: python3 resid.py Y0 nY seed
import sys, math, time, json, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH141')
from common import *
Y0 = int(float(sys.argv[1])); nY = int(sys.argv[2]); seed = int(sys.argv[3])
CP = 0.692543094
rng = np.random.default_rng(seed)
Q, Pp, Nn, S, n_max = directions(Y0)
phi0, lam0 = phases(Y0, Nn)
t0 = time.time(); F, M = profile_tables(lam0, S, Nn); print("tables", round(time.time() - t0, 1), "s, D =", len(Q), flush=True)
kap = CP * (lam0 / 2) ** (1 / 3)
Fm = F.mean(1); Mm = M.mean(1)
HY = int(200 * math.sqrt(Y0)); Ys = np.sort(Y0 + rng.integers(0, HY, nY))
T = Y0 ** (1 / 6)
V = np.zeros(nY); P = np.zeros(nY); R = np.zeros(nY); Wsum = np.zeros(nY); mu_law = np.zeros(nY)
for it, Y in enumerate(Ys):
    Y = int(Y)
    hull, edges = hull_edges(Y); V[it] = len(hull)
    # exact per-edge weights 1 - kappa_e K_e, K_e = steps = k-1 in common's convention, kappa_e from lambda_e
    w = 0.0
    for (q, p, k, xm) in edges:
        n = q * p; lam = 2 * n ** 1.5 / math.sqrt(Y + 1); w += 1 - CP * (lam / 2) ** (1 / 3) * (k - 1)
    Wsum[it] = w
    z = Y ** BETA; A = Y ** 0.5; mu_law[it] = CP * Y ** (1 / 3) * math.log(A / z)
    phi, lam = phases(Y, Nn); fv = interp_rows(F, phi); mv = interp_rows(M, phi)
    P[it] = (fv - Fm).sum(); R[it] = ((fv - Fm) - kap * (mv - Mm)).sum()
def c(a, b): return float(np.corrcoef(a, b)[0, 1])
dV = V - V.mean(); Rc = R - R.mean(); Pc = P - P.mean()
Qr = dV - Rc
u = Qr / Qr.std(ddof=1)
ident = (V - mu_law) - (Wsum + 1 - CP)
out = dict(Y0=Y0, nY=nY, seed=seed, T=T, sdV=float(V.std(ddof=1)), sdR=float(R.std(ddof=1)), sdP=float(P.std(ddof=1)),
           sdQ=float(Qr.std(ddof=1)), sdQ_T=float(Qr.std(ddof=1) / T), sdV_T=float(V.std(ddof=1) / T),
           kurtQ=float((u ** 4).mean()), skewQ=float((u ** 3).mean()), maxu=float(np.abs(u).max()),
           corrQR=c(Qr, Rc), corrQP=c(Qr, Pc), corrVR=c(V, R), corrVP=c(V, P),
           corrQ_W=c(Qr, Wsum - Rc), ident_mean=float(ident.mean()), ident_sd=float(ident.std(ddof=1)),
           meanV_over_law=float((V / mu_law).mean()), slopeVR=float(np.polyfit(Rc, dV, 1)[0]),
           frac_gt2=float((np.abs(u) > 2).mean()), frac_gt3=float((np.abs(u) > 3).mean()))
print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items()}))
json.dump(dict(out, Ys=Ys.tolist(), V=V.tolist(), P=P.tolist(), R=R.tolist(), W=Wsum.tolist(), mu=mu_law.tolist()), open(f"resid_{Y0}.json", "w"))
print("done", round(time.time() - t0, 1), "s")
