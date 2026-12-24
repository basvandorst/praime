# RMT saturation deficit for the bin prime sum A = sum_{p in [lo,hi) M} chi(p), chi primitive real of conductor q and parity a (0 even, 1 odd).
# Semiclassical symplectic/GUE model (derivation in DERIVATION.md):
#   E[A^2] - pi_all  ~=  D(q, a) = int int_bin dx dx' w(x) w(x') (x x')^{-1/2} Psi(log(x/x'); c(x x')),  w = 1/log x,
#   Psi(y; c) = -2 int_0^{gamma_c} cos(gamma y) (c - rho(gamma)) dgamma,  c = log sqrt(x x') / (2 pi),
#   rho(gamma) = (1/2pi) [log(q/pi) + Re psi(1/4 + a/2 + i gamma/2)]  (mean zero density of Lambda(s, chi)),  gamma_c: rho = c.
# The diagonal 2 pi c delta(y) term gives exactly pi_all (checked below), so D is the whole deviation of the GUE part from pi_all.
import sys, math, numpy as np; from scipy.special import digamma
M = float(sys.argv[1]); lo, hi = float(sys.argv[2]), float(sys.argv[3]); out = sys.argv[4]
T = np.linspace(math.log(lo * M), math.log(hi * M), 161); dT = T[1] - T[0]           # t = log x
G = np.linspace(0.0, 400.0, 16001); dG = G[1] - G[0]
def rho(q, a):
    return (math.log(q / math.pi) + np.real(digamma(0.25 + a / 2 + 0.5j * G))) / (2 * math.pi)
# (t, t') grid -> y = t - t', s = (t + t')/2
TT, TP = np.meshgrid(T, T, indexing='ij'); Y = TT - TP; Sm = 0.5 * (TT + TP)
Wt = np.exp(0.5 * T) / T               # w(x) x^{1/2}, times dx = x dt gives x^{1/2}/log x * x dt ... careful:
# integrand dx dx' w w' (x x')^{-1/2} = (x dt)(x' dt') (x x')^{-1/2} / (log x log x') = (x x')^{1/2} / (t t') dt dt'
WW = np.outer(Wt, Wt) * dT * dT
# check: diagonal term 2 pi c delta(y): int dx w^2 log x = int dx / log x = pi_all (Plancherel); numerically with delta -> 1/dt
pi_all_model = (np.exp(T) / T * dT).sum(); print('diagonal term = int dx/log x = %.3f  (pi_all of the model; actual prime count differs by the usual pi(x) fluctuation)' % pi_all_model)
ys = np.linspace(Y.min(), Y.max(), 121); ss = np.linspace(Sm.min(), Sm.max(), 41)
qs = np.exp(np.linspace(math.log(3), math.log(8e5), 90))
res = {0: [], 1: []}
for a in (0, 1):
    for q in qs:
        r = rho(q, a)
        Psi = np.zeros((len(ys), len(ss)))
        for j, s in enumerate(ss):
            c = s / (2 * math.pi); gap = np.maximum(c - r, 0.0)              # (c - rho)_+ on the gamma grid
            if gap[-1] > 0: print('warning: gamma grid too short for q=%.0f' % q)
            Psi[:, j] = -2 * (np.cos(np.outer(ys, G)) * gap[None, :]).sum(axis=1) * dG
        # interpolate onto (t, t') grid: bilinear via two 1-D interps
        iy = np.interp(Y.ravel(), ys, np.arange(len(ys))); js = np.interp(Sm.ravel(), ss, np.arange(len(ss)))
        i0 = np.clip(iy.astype(int), 0, len(ys) - 2); j0 = np.clip(js.astype(int), 0, len(ss) - 2); fy = iy - i0; fs = js - j0
        P = ((1 - fy) * (1 - fs) * Psi[i0, j0] + fy * (1 - fs) * Psi[i0 + 1, j0] + (1 - fy) * fs * Psi[i0, j0 + 1] + fy * fs * Psi[i0 + 1, j0 + 1]).reshape(Y.shape)
        D = (WW * P).sum()
        res[a].append(D)
        print('a=%d q=%9.1f  D=%+9.3f  D/pi_all=%+.4f  gamma_c(mid)=%.2f' % (a, q, D, D / pi_all_model, 2 * math.pi * math.exp(ss[len(ss) // 2]) / q), flush=True)
np.savez(out, qs=qs, D0=np.array(res[0]), D1=np.array(res[1]), pi_all_model=pi_all_model)
