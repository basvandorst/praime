# gapH150: per-direction residual q_v = (E_v - kappa_v K_v) - (f_v - kappa_v m_v)(phi_v); identity check, class structure, scaling.
# usage: python3 qclass.py Y0 nY seed
import sys, math, time, json, numpy as np
from common import *
from sympy import factorint
Y0 = int(float(sys.argv[1])); nY = int(sys.argv[2]); seed = int(sys.argv[3]); H = 100.0
CP = 0.692543094
SC = "/tmp/claude-1000/s/369893850648/scratchpad/gapH144/"; TB = sys.argv[4] if len(sys.argv) > 4 else SC + f"tables_{Y0}.npz"
d = np.load(TB); Qd, Pp, Nn, S, F, M, kap = (d[k] for k in ("Q", "Pp", "Nn", "S", "F", "M", "kap"))
D = len(Qd); idx = {(int(q), int(p)): i for i, (q, p) in enumerate(zip(Qd, Pp))}
T = Y0 ** (1 / 6); ell = (0.5 - BETA) * math.log(Y0)
rng = np.random.default_rng(seed); HY = int(2 * math.sqrt(Y0) * H); Ys = np.sort(Y0 + rng.integers(0, HY, nY))
t0 = time.time()
Wv = np.zeros((nY, D)); Rv = np.zeros((nY, D)); V = np.zeros(nY); Woth = np.zeros(nY); noth = np.zeros(nY); mu = np.zeros(nY)
for it, Y in enumerate(Ys):
    Y = int(Y); hull, edges = hull_edges(Y); V[it] = len(hull)
    mu[it] = CP * Y ** (1 / 3) * (0.5 - BETA) * math.log(Y)
    for (q, p, k, xm) in edges:
        n = q * p; lam = 2 * n ** 1.5 / math.sqrt(Y + 1); w = 1 - CP * (lam / 2) ** (1 / 3) * (k - 1)
        i = idx.get((q, p))
        if i is None: Woth[it] += w; noth[it] += 1
        else: Wv[it, i] = w
    phi, lam = phases(Y, Nn)
    Rv[it] = interp_rows(F, phi) - kap * interp_rows(M, phi)
print("hulls", round(time.time() - t0, 1), "s; D =", D, "mean other edges", noth.mean(), flush=True)
qv = Wv - Rv                      # per-direction residual, (nY, D)
R = Rv.sum(1); Qm = qv.sum(1); Qf = Qm + Woth
ident = (V - mu) - (Qf + R + 1 - CP)
# per-direction distribution
mq = qv.mean(0); sq = qv.std(0, ddof=1)
lam0 = 2 * Nn.astype(float) ** 1.5 / math.sqrt(Y0 + 1)
# coherence
un, inv = np.unique(Nn, return_inverse=True)
Sn = np.zeros((nY, len(un)))
for it in range(nY): Sn[it] = np.bincount(inv, weights=qv[it], minlength=len(un))
def sqfree(n):
    s = 1
    for p, e in factorint(int(n)).items():
        if e % 2: s *= p
    return s
sf = np.array([sqfree(n) for n in un]); us, cinv = np.unique(sf, return_inverse=True)
Sc = np.zeros((nY, len(us)))
for j in range(len(us)): Sc[:, j] = Sn[:, cinv == j].sum(1)
indep = float((sq ** 2).sum()); diag_n = float(Sn.var(0, ddof=1).sum()); diag_c = float(Sc.var(0, ddof=1).sum()); tot = float(Qm.var(ddof=1))
# lambda shares
s05 = lam0 < 0.5; var05 = float(qv[:, s05].sum(1).var(ddof=1)); var_ge05 = float(qv[:, ~s05].sum(1).var(ddof=1))
# class concentration: cumulative share of diag_c by s
vc = Sc.var(0, ddof=1); order = np.argsort(us); cum = np.cumsum(vc[order]) / vc.sum()
S80 = int(us[order][np.searchsorted(cum, 0.8)])
# per-lambda bins of Var q_v and mean q_v
bins = [0, 0.1, 0.25, 0.5, 1, 2, 4, 8, 40.1]
lb = []
for a, b in zip(bins[:-1], bins[1:]):
    m = (lam0 >= a) & (lam0 < b)
    if m.sum(): lb.append(dict(lo=a, hi=b, count=int(m.sum()), var_sum=float((sq[m] ** 2).sum()), mean_abs_mq=float(np.abs(mq[m]).mean()), max_sd=float(sq[m].max()), max_abs=float(np.abs(qv[:, m]).max())))
def c(a, b): return float(np.corrcoef(a, b)[0, 1])
u = (Qf - Qf.mean()) / Qf.std(ddof=1)
out = dict(Y0=Y0, nY=nY, seed=seed, T=T, ell=ell, D=D, ident_mean=float(ident.mean()), ident_sd=float(ident.std(ddof=1)),
           sdV=float(V.std(ddof=1)), sdR=float(R.std(ddof=1)), sdQm=float(Qm.std(ddof=1)), sdQf=float(Qf.std(ddof=1)), sdWoth=float(Woth.std(ddof=1)),
           corrQfR=c(Qf, R), corrQmR=c(Qm, R), corrQmQf=c(Qm, Qf),
           var_tot=tot, indep=indep, diag_n=diag_n, diag_c=diag_c,
           pair_share=(diag_n - indep) / tot, class_share=(diag_c - diag_n) / tot, between_share=(tot - diag_c) / tot, indep_share=indep / tot,
           var_T2ell=tot / (T * T * ell), var_T2ell2=tot / (T * ell) ** 2, varQf_T2ell=float(Qf.var(ddof=1)) / (T * T * ell),
           share_lam05=var05 / tot, var_ge05_over_tot=var_ge05 / tot,
           max_abs_q=float(np.abs(qv).max()), max_mean_abs=float(np.abs(mq).max()), max_sd=float(sq.max()),
           kurtQf=float((u ** 4).mean()), skewQf=float((u ** 3).mean()), m6Qf=float((u ** 6).mean()),
           S80=S80, n_classes=len(us), n_n=len(un), lam_bins=lb)
print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in out.items() if k != "lam_bins"}))
for r in lb: print(r)
json.dump(dict(out, Ys=Ys.tolist(), V=V.tolist(), R=R.tolist(), Qm=Qm.tolist(), Qf=Qf.tolist()), open(f"qclass_{Y0}_{seed}.json", "w"))
print("done", round(time.time() - t0, 1), "s")
