# gapH131 Task C / P4, P5: 2048 consecutive Y from 100012345: V, V_small (edges with n < 100, < 300), Ptilde, R; spectra and lags.
import sys, math, json, time, numpy as np
from common import *
Y0 = 100000000; YS = 100012345; CNT = 2048
Q, Pp, Nn, S, n_max = directions(Y0)
phi0, lam0 = phases(Y0, Nn)
F, M = profile_tables(lam0, S, Nn)
xv = np.sqrt(Y0 * Q / Pp)
# <ell>(x) from the kernel run at 1e8 if present, else from this stretch (first pass)
try:
    d = np.load("kernel_100000000_131.npz"); ellbar0 = d["ellbar"]; ex = el = None
except Exception:
    ex = el = None
V = np.zeros(CNT); Vs100 = np.zeros(CNT); Vs300 = np.zeros(CNT); Pt = np.zeros(CNT); Mq = np.zeros(CNT)
EX = []; EL = []
t0 = time.time()
for it, Y in enumerate(range(YS, YS + CNT)):
    hull, edges = hull_edges(Y)
    V[it] = len(hull)
    nn = np.array([e[0] * e[1] for e in edges])
    Vs100[it] = (nn < 100).sum(); Vs300[it] = (nn < 300).sum()
    for e in edges: EX.append(e[3]); EL.append(e[0] * (e[2] - 1))
    phi, lam = phases(Y, Nn)
    Pt[it] = interp_rows(F, phi).sum(); Mq[it] = (Q * interp_rows(M, phi)).sum()
if ex is None: ex, el = np.array(EX), np.array(EL)
# local mean edge length <ell>(x) in log-x bins
lb = np.linspace(math.log(Y0 ** BETA), math.log(Y0 ** 0.5), 13)
idx = np.clip(np.digitize(np.log(ex), lb) - 1, 0, 11)
ellbar = np.array([el[idx == k].mean() for k in range(12)])
kap = Q / np.interp(np.log(xv), 0.5 * (lb[1:] + lb[:-1]), ellbar)
# R needs per-direction kappa: recompute sums with kappa weights
R = np.zeros(CNT)
for it, Y in enumerate(range(YS, YS + CNT)):
    phi, lam = phases(Y, Nn)
    R[it] = interp_rows(F, phi).sum() - (kap * interp_rows(M, phi)).sum()
print("hulls+tables", round(time.time() - t0, 1), "s")
def corr(a, b): return float(np.corrcoef(a, b)[0, 1])
dV = V - V.mean(); dP = Pt - Pt.mean(); dR = R - R.mean(); dS = Vs100 - Vs100.mean(); dS3 = Vs300 - Vs300.mean()
print(f"V: mean {V.mean():.1f} sd {V.std(ddof=1):.2f}; V_small(n<100): mean {Vs100.mean():.1f} sd {Vs100.std(ddof=1):.2f}; n<300: mean {Vs300.mean():.1f} sd {Vs300.std(ddof=1):.2f}")
print(f"corr(V,P~) {corr(dV,dP):.3f}  corr(V,R) {corr(dV,dR):.3f}  corr(V,Vsmall100) {corr(dV,dS):.3f}  corr(V,Vsmall300) {corr(dV,dS3):.3f}  corr(P~,R) {corr(dP,dR):.3f}")
# power above period 1000
n = CNT; w = np.hanning(n); fr = np.fft.rfftfreq(n); per = 1 / np.maximum(fr, 1e-12); low = (per > 1000) & (fr > 0)
def spec(a): return np.abs(np.fft.rfft((a - a.mean()) * w)) ** 2
SV, SS, SS3, SP, SR = spec(V), spec(Vs100), spec(Vs300), spec(Pt), spec(R)
print(f"share of V power above period 1000: {SV[low].sum()/SV[1:].sum():.3f}; V_small100 power above 1000 / V power above 1000: {SS[low].sum()/SV[low].sum():.3f}; n<300: {SS3[low].sum()/SV[low].sum():.3f}")
print(f"P~ share above 1000: {SP[low].sum()/SP[1:].sum():.3f}; R share above 1000: {SR[low].sum()/SR[1:].sum():.3f}")
# V with V_small regressed out: low-frequency power ratio
beta = np.polyfit(dS, dV, 1)[0]; res = dV - beta * dS; Sres = spec(res)
print(f"V low power after regressing out V_small100: ratio {Sres[low].sum()/SV[low].sum():.3f} (slope {beta:.2f})")
# lags
lags = list(range(-400, 401, 10))
def cc(a, b):
    out = []
    for L in lags:
        if L >= 0: out.append(corr(a[L:], b[:n - L]))
        else: out.append(corr(a[:n + L], b[-L:]))
    return np.array(out)
ccP = cc(dV, dP); ccR = cc(dV, dR)
iP = int(np.argmax(ccP)); iR = int(np.argmax(ccR))
print(f"cross-corr V(Y+L) vs P~(Y): max {ccP[iP]:.3f} at lag {lags[iP]}; at lag 0: {ccP[lags.index(0)]:.3f}")
print(f"cross-corr V(Y+L) vs R(Y):  max {ccR[iR]:.3f} at lag {lags[iR]}; at lag 0: {ccR[lags.index(0)]:.3f}")
print("kappa: mean over directions with lambda<8:", float(kap[lam0 < 8].mean()), " <ell>(x) by bin:", np.round(ellbar, 1).tolist())
json.dump(dict(V=V.tolist(), Vs100=Vs100.tolist(), Vs300=Vs300.tolist(), Pt=Pt.tolist(), R=R.tolist(), lags=lags, ccP=ccP.tolist(), ccR=ccR.tolist(),
               ellbar=ellbar.tolist(), kappa_mean=float(kap[lam0 < 8].mean())), open("taskc.json", "w"))
