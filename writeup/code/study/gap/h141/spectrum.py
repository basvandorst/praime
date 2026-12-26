# gapH141 P4: spectrum of Q vs R over 2048 consecutive Y at 1e8.
import sys, math, time, json, numpy as np
sys.path.insert(0, '/tmp/claude-1000/s/369893850648/scratchpad/gapH141')
from common import *
Y0 = 10 ** 8; YS = 100047001; CNT = 2048; CP = 0.692543094
Q, Pp, Nn, S, n_max = directions(Y0)
phi0, lam0 = phases(Y0, Nn)
t0 = time.time(); F, M = profile_tables(lam0, S, Nn); kap = CP * (lam0 / 2) ** (1 / 3)
Fm = F.mean(1); Mm = M.mean(1)
V = np.zeros(CNT); P = np.zeros(CNT); R = np.zeros(CNT)
for it, Y in enumerate(range(YS, YS + CNT)):
    V[it] = len(hull_edges(Y)[0]); phi, lam = phases(Y, Nn); fv = interp_rows(F, phi); mv = interp_rows(M, phi)
    P[it] = (fv - Fm).sum(); R[it] = ((fv - Fm) - kap * (mv - Mm)).sum()
dV = V - V.mean(); Rc = R - R.mean(); Pc = P - P.mean(); Qr = dV - Rc
n = CNT; w = np.hanning(n); fr = np.fft.rfftfreq(n)
def spec(a): return np.abs(np.fft.rfft((a - a.mean()) * w)) ** 2
SV, SR, SP, SQ = spec(V), spec(R), spec(P), spec(Qr)
def locmed(Sx, i, h=10):
    lo, hi = max(1, i - h), min(len(Sx), i + h + 1); idx = [j for j in range(lo, hi) if j != i]; return float(np.median(Sx[idx]))
top = np.argsort(SR[1:])[::-1][:3] + 1
rows = []
for i in top:
    rows.append(dict(bin=int(i), period=float(1 / fr[i]), SR_over_med=SR[i] / locmed(SR, i), SV_over_med=SV[i] / locmed(SV, i),
                     SQ_over_med=SQ[i] / locmed(SQ, i), SQ_over_SR=float(SQ[i] / SR[i])))
low = (fr > 0) & (fr < 1 / 1000)
def c(a, b): return float(np.corrcoef(a, b)[0, 1])
out = dict(YS=YS, CNT=CNT, corrVR=c(V, R), corrVP=c(V, P), corrQR=c(Qr, Rc), sdQ=float(Qr.std()), sdV=float(V.std()),
           share_low_V=float(SV[low].sum() / SV[1:].sum()), share_low_Q=float(SQ[low].sum() / SQ[1:].sum()),
           share_low_R=float(SR[low].sum() / SR[1:].sum()), lines=rows,
           # power of Q in the depth band (periods 300-1000) relative to V
           band_Q_over_V=float(SQ[(fr > 1 / 1000) & (fr < 1 / 300)].sum() / SV[(fr > 1 / 1000) & (fr < 1 / 300)].sum()),
           white_Q_over_V=float(SQ[fr > 1 / 50].sum() / SV[fr > 1 / 50].sum()))
print(json.dumps(out, indent=1, default=float))
json.dump(dict(out, V=V.tolist(), R=R.tolist(), P=P.tolist()), open("spectrum_1e8.json", "w"), default=float)
print("done", round(time.time() - t0, 1), "s")
