# Saturation (Heisenberg-deficit) model of 9ii/DERIVATION.md Sec. 3, per conductor type, sharp cell [lo, hi).
# D(q,a) = E[A^2] - pi_all for the full-cell prime sum A = sum_p chi(p), chi primitive real, conductor q, parity a.
# Class 1 (k = 1 mod 4): S_k = (A[k,0] + A[4k,1])/2 ; class 3: S_k = (A[k,1] + A[4k,0])/2 ; P_k ~ pi_all/2.
# V_model(k, class) = [D(k,a1) + D(4k,a2)] / (2 pi_all)  (independent L-functions, cross term 0).
import sys, math, numpy as np, json; from scipy.special import digamma
lo, hi = 450000.0, 600000.0; xc = math.sqrt(lo * hi)
T = np.linspace(math.log(lo), math.log(hi), 161); dT = T[1] - T[0]
G = np.linspace(0.0, 400.0, 16001); dG = G[1] - G[0]
def rho(q, a): return (math.log(q / math.pi) + np.real(digamma(0.25 + a / 2 + 0.5j * G))) / (2 * math.pi)
TT, TP = np.meshgrid(T, T, indexing='ij'); Y = TT - TP; Sm = 0.5 * (TT + TP)
Wt = np.exp(0.5 * T) / T; WW = np.outer(Wt, Wt) * dT * dT
pi_all = (np.exp(T) / T * dT).sum(); print('pi_all model %.1f' % pi_all)
ys = np.linspace(Y.min(), Y.max(), 121); ss = np.linspace(Sm.min(), Sm.max(), 41)
def D(q, a):
    r = rho(q, a); Psi = np.zeros((len(ys), len(ss)))
    for j, s in enumerate(ss):
        c = s / (2 * math.pi); gap = np.maximum(c - r, 0.0)
        Psi[:, j] = -2 * (np.cos(np.outer(ys, G)) * gap[None, :]).sum(axis=1) * dG
    iy = np.interp(Y.ravel(), ys, np.arange(len(ys))); js = np.interp(Sm.ravel(), ss, np.arange(len(ss)))
    i0 = np.clip(iy.astype(int), 0, len(ys) - 2); j0 = np.clip(js.astype(int), 0, len(ss) - 2); fy = iy - i0; fs = js - j0
    P = ((1 - fy) * (1 - fs) * Psi[i0, j0] + fy * (1 - fs) * Psi[i0 + 1, j0] + (1 - fy) * fs * Psi[i0, j0 + 1] + fy * fs * Psi[i0 + 1, j0 + 1]).reshape(Y.shape)
    return float((WW * P).sum())
# 1/6-octave grid 0.3 .. 9 plus the 9ww bands
edges = 0.3 * 2.0 ** (np.arange(0, 30) / 6.0); edges = edges[edges <= 9.5]
rows = []
for i in range(len(edges) - 1):
    rm = math.sqrt(edges[i] * edges[i + 1]); k = rm * xc
    d = {(q, a): D(q * k, a) for q in (1, 4) for a in (0, 1)}
    V1 = (d[(1, 0)] + d[(4, 1)]) / (2 * pi_all); V3 = (d[(1, 1)] + d[(4, 0)]) / (2 * pi_all)
    rows.append(dict(lo=edges[i], hi=edges[i + 1], r=rm, V1=V1, V3=V3, D=V1 - V3, Dk0=d[(1, 0)], Dk1=d[(1, 1)], D4k0=d[(4, 0)], D4k1=d[(4, 1)]))
    print('[%.3f,%.3f) r=%.3f  V1 %+.4f  V3 %+.4f  V1-V3 %+.5f   D(k,0) %+.1f D(k,1) %+.1f D(4k,0) %+.1f D(4k,1) %+.1f' % (edges[i], edges[i + 1], rm, V1, V3, V1 - V3, d[(1, 0)], d[(1, 1)], d[(4, 0)], d[(4, 1)]), flush=True)
json.dump(dict(pi_all=pi_all, rows=rows), open('sat2.json', 'w'), indent=1)
