# Full symplectic RMT model for the bin prime sum A = sum_{p in [lo,hi)M} chi(p), chi primitive real, conductor q, parity a.
# Zeros gamma > 0 of Lambda(s, chi) = determinantal process with the USp hard-edge kernel in the unfolded variable x = N(gamma) = int_0^gamma rho:
#   K(x, y) = S(x - y) - S(x + y),  S(t) = sin(pi t)/(pi t);   1-level K(x, x) = 1 - sin(2 pi x)/(2 pi x).
#   rho(gamma) = (1/2pi) [log(q/pi) + Re psi(1/4 + a/2 + i gamma/2)].
# Explicit formula: A = -F - sq, F = sum_{gamma > 0} H(gamma), H = 2 Re h, h(gamma) = int_bin x^{-1/2 + i gamma} / log x dx; sq = prime-power correction.
#   E[A^2] = Var F + (E F + sq)^2,  Var F = int H^2 K(x,x) rho dgamma - int int H H' K(x,x')^2 rho rho' dgamma dgamma' (+ tail beyond Gamma).
# Output per (q, a): Dfull = E[A^2] - li_bin, Dgue = same without the image and 1-level terms, EF + sq.
import sys, math, numpy as np; from scipy.special import digamma
M = float(sys.argv[1]); lo, hi = float(sys.argv[2]), float(sys.argv[3]); out = sys.argv[4]
GAM = float(sys.argv[5]) if len(sys.argv) > 5 else 80.0; dg = 0.02
G = np.arange(0.0, GAM + dg / 2, dg)
T = np.linspace(math.log(lo * M), math.log(hi * M), 3001); dT = T[1] - T[0]; X = np.exp(T)
li = (X / T * dT).sum()
def hfun(g):   # h(gamma) = int x^{-1/2+i gamma}/log x dx = int e^{t/2} e^{i gamma t} / t dt
    g = np.asarray(g, float); base = np.exp(0.5 * T) / T * dT
    out = np.empty(len(g), complex)
    for i0 in range(0, len(g), 400):
        gg = g[i0:i0 + 400]; out[i0:i0 + 400] = (np.exp(1j * np.outer(gg, T)) * base[None, :]).sum(axis=1)
    return out
h = hfun(G); H = 2 * h.real
# prime powers in the bin: sq = sum_{p^k in bin, k>=2} 1/k  (chi(p^k) = 1 for even k; odd k >= 3 carries chi(p): we keep only even k, tiny anyway)
from sympy import primerange
sq = sum(0.5 for p in primerange(int(math.sqrt(lo * M)), int(math.sqrt(hi * M)) + 1)) + sum(0.25 for p in primerange(int((lo * M) ** 0.25), int((hi * M) ** 0.25) + 1))
# tail of |h|^2 beyond GAM (coarse exact quadrature to 3000, then 1/gamma^2 extrapolation)
Gt = np.arange(GAM, 3000.0, 0.25); ht = hfun(Gt); h2t = np.abs(ht) ** 2
print('M=%.0f bin [%.2f,%.2f): li = %.3f, sq = %.2f, int|h|^2 (|gamma|<GAM) = %.2f, tail to 3000 = %.2f, 2 pi int w^2 dx = %.2f' % (M, lo, hi, li, sq, 2 * (np.abs(h) ** 2 * dg).sum(), 2 * (h2t * 0.25).sum(), 2 * math.pi * (X / T ** 2 * dT).sum()))
qs = np.exp(np.linspace(math.log(3), math.log(8e5), 70)); res = {0: [], 1: []}
cbar = math.log(0.55 * M) / (2 * math.pi)
for a in (0, 1):
    for q in qs:
        rho = (math.log(q / math.pi) + np.real(digamma(0.25 + a / 2 + 0.5j * G))) / (2 * math.pi)
        N = np.concatenate([[0.0], np.cumsum(0.5 * (rho[1:] + rho[:-1]) * dg)])        # unfolded coordinate
        Dm = N[:, None] - N[None, :]; Sm = np.sinc(Dm); del Dm                           # np.sinc(t) = sin(pi t)/(pi t)
        Sp = np.sinc(N[:, None] + N[None, :])
        Hr = H * rho * dg
        one = 1 - np.sinc(2 * N)                                                          # 1-level density factor
        diag_g = (H * H * rho * dg).sum(); diag_f = (H * H * one * rho * dg).sum()
        off_g = Hr @ (Sm ** 2) @ Hr
        Kf = Sm - Sp; off_f = Hr @ (Kf ** 2) @ Hr; del Kf, Sm, Sp
        EF = (H * one * rho * dg).sum()
        # tail: saturated/unsaturated diagonal minus GUE off-diagonal ~ 2 int |h|^2 min(rho, cbar): for gamma > GAM rho is smooth
        rhot = (math.log(q / math.pi) + np.real(digamma(0.25 + a / 2 + 0.5j * Gt))) / (2 * math.pi)
        tail = 2 * (h2t * np.minimum(rhot, cbar) * 0.25).sum() + 2 * h2t[-1] * Gt[-1] * min(rhot[-1], cbar)   # last: int_{3000}^inf c/g^2
        varg = diag_g - off_g + tail; varf = diag_f - off_f + tail
        Dgue = varg - li; Dfull = varf + (EF + sq) ** 2 - li
        res[a].append((Dgue, Dfull, EF + sq, varf - li))
        print('a=%d q=%9.1f  Dgue=%+8.2f  Dfull=%+8.2f  (EF+sq)=%+6.2f  Var_full-li=%+8.2f  tail=%.2f  diag_g-li=%+.2f' % (a, q, Dgue, Dfull, EF + sq, varf - li, tail, diag_g + tail * 0 - li), flush=True)
np.savez(out, qs=qs, R0=np.array(res[0]), R1=np.array(res[1]), li=li, sq=sq)
