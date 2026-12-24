"""Analytic kernel for the Z-twin law (KNOTS 9), square frequencies only, full Moebius sum, no split, no fitted constant.

Num = sum_{p != p'} sum_{k odd sqfree} Phi(k/M) chi_D(k),  D = pp',  Phi(x) = x^4 e^{-x^2/2}.
Moebius: 1_sqfree(k) = sum_{a^2 | k} mu(a);  Poisson in b for T_D(X) = sum_{b odd >= 1} Phi(b/X) chi_D(b) (chi_D even, primitive, Gauss sum sqrt D):
  T_D(X) = (X / (2 sqrt D)) [ sum_l chi_D(l) Phihat(l X / D) - (chi_D(2)/2) sum_l chi_D(l) Phihat(l X / (2D)) ],  Phihat(y) = sqrt(2pi) e^{-z^2/2}(z^4 - 6 z^2 + 3), z = 2 pi y.
Square frequencies l = j^2 (chi_D = 1):  sum_{j >= 1} F(j / J) with F(y) = Phihat(y^2), J = sqrt(D / X) = a sqrt(D/M):
  sum_{j>=1} F(j/J) = (J/2) Fhat(0) - F(0)/2 + J sum_{m>=1} Fhat(m J)      (Poisson again; exact)
The (J/2) Fhat(0) terms carry sum_{a odd} mu(a)/a = 0 and cancel.  The rest gives, after dividing by Den = N (4/pi^2) M int Phi and using Phihat(0) = 2 int Phi:
  g - 1 = -(1/N) sum_{p != p'} (pp')^{-1/2} [ K(J_D) - (chi_D(2)/2) K(sqrt 2 J_D) ],   J_D = sqrt(pp'/M),
  K(J) = (pi^2/8) sum_{a odd sqfree} mu(a)/a^2 * K1(a J),   K1(J) = 1 - 2 J sum_{m>=1} Fhat(mJ) / F(0).
K1(J) -> 1 (J -> inf: Euler-Maclaurin regime) and K1(J) -> 0 (J -> 0: no deficit when D << M).
Non-square frequencies (the HMS / small-moduli part) are NOT included: the comparison with the exact enumeration measures them.
Usage: zkernel_theory.py  -> table for P = 397, 1997, 9973, 49993, 99989 with the exact / measured kernels typed in from the logs.
"""
import math, sys, numpy as np
from sympy import mobius
MEXP = 6 if 'm=6' in sys.argv else 4
MIXED_MODE = 'none' if 'mixed=none' in sys.argv else 'even4'
CLS = 3 if 'c=3' in sys.argv else (0 if 'c=all' in sys.argv else 1)   # residue class of the primes mod 4; 0 = all odd primes

# ---- F and its Fourier transform, tabulated once
def F(y):   # F(y) = Phihat(y^2), Phi(x) = x^m e^{-x^2/2}
    z = 2 * math.pi * y * y
    if MEXP == 4: return math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**4 - 6 * z**2 + 3)
    return -math.sqrt(2 * math.pi) * np.exp(-z * z / 2) * (z**6 - 15 * z**4 + 45 * z**2 - 15)
Y = np.linspace(-2.5, 2.5, 20001); dy = Y[1] - Y[0]; FY = F(Y); F0 = float(F(np.array([0.0]))[0])
XI = np.arange(0, 40.0, 0.002)
FH = np.concatenate([np.cos(2 * math.pi * np.outer(XI[i:i+500], Y)) @ FY for i in range(0, len(XI), 500)]) * dy
def Fhat(xi): return np.interp(np.abs(xi), XI, FH, right=0.0)
print('F(0) = %.6f, Fhat(0) = %.6f (= int F), Fhat(5) = %.3e, Fhat(10) = %.3e' % (F0, FH[0], Fhat(5.0), Fhat(10.0)))
JG = np.exp(np.linspace(math.log(0.02), math.log(400.0), 3000))
def K1_grid(J):
    out = np.empty_like(J)
    for i, j in enumerate(J):
        ms = np.arange(1, int(40 / j) + 2)
        out[i] = 1 - 2 * j * Fhat(ms * j).sum() / F0
    return out
K1G = K1_grid(JG)
def K1(J): return np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), K1G, left=K1G[0], right=1.0)
AMAX = 201
MU = [(a, int(mobius(a))) for a in range(1, AMAX + 1, 2) if mobius(a) != 0]
KG = np.zeros_like(JG)
for a, mu in MU: KG += mu / a**2 * K1(a * JG)
KG *= math.pi**2 / 8
def K(J): return np.interp(np.log(np.atleast_1d(J).astype(float)), np.log(JG), KG, left=KG[0], right=1.0)
print('K1(J) and K(J):')
for j in (0.5, 1, 1.5, 2, 3, 5, 7, 10, 20, 50): print('   J = %5.1f  K1 = %.4f  K = %.4f' % (j, K1(j)[0], K(j)[0]))

def primes_1mod4(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[((p % 4 == CLS) | (CLS == 0)) & (p >= 3)]

def predict(P0, us):
    Q = primes_1mod4(P0).astype(float); N = len(Q); P = Q[-1]
    w = Q ** -0.5; eps = np.where((Q % 8 == 1) | (Q % 8 == 7), 1.0, -1.0)   # (2/p)
    W2 = w.sum()**2 - (w * w).sum()
    out = []
    for u in us:
        M = P ** u
        S = 0.0
        for i0 in range(0, N, 500):
            Qc = Q[i0:i0 + 500]
            JD = np.sqrt(np.outer(Qc, Q) / M)
            KD = K(JD.ravel()).reshape(JD.shape); K2 = K(math.sqrt(2) * JD.ravel()).reshape(JD.shape)
            ww = np.outer(w[i0:i0 + 500], w); ee = np.outer(eps[i0:i0 + 500], eps)
            if CLS == 0:
                # CORRECTED (03:40 UTC, after the first exact run): for pp' = 3 mod 4 the Jacobi symbol (pp'/k) is the EVEN Kronecker character
                # of discriminant 4pp' (conductor 4pp', Gauss sum 2 sqrt(pp')), not an odd one.  Mixed pairs therefore contribute
                # -(1/2)(pp')^{-1/2} K(2 sqrt(pp'/M)) each, and no 2-term (2 divides the conductor).  MIXED_MODE = 'none' is the first, wrong prediction.
                same = (np.outer(Qc % 4, np.ones(N)) == np.outer(np.ones(len(Qc)), Q % 4))
                if MIXED_MODE == 'none': ww = ww * same
                else:
                    K4 = K(2 * JD.ravel()).reshape(JD.shape)
                    S += (ww * (~same) * 0.5 * K4).sum(); ww = ww * same
            for r in range(len(Qc)): ww[r, i0 + r] = 0.0
            S += (ww * (KD - 0.5 * ee * K2)).sum()
        out.append(S / W2)   # kernel in units W^2/N;  g - 1 = -(W2/N) * kernel
    return N, P, W2 / N, out

exact = {397: {1.1: .675, 1.2: .620, 1.3: .560, 1.4: .478, 1.5: .372, 1.6: .256, 1.7: .120, 1.8: .038, 1.9: .016, 2.0: .003},
         1997: {1.2: .719, 1.3: .659, 1.4: .564, 1.5: .446, 1.6: .321, 1.7: .195, 1.8: .058, 1.9: .017, 2.0: .003},
         9973: {1.2: .779, 1.3: .733, 1.4: .644, 1.5: .540, 1.6: .414},
         49993: {1.2: .796, 1.4: .757, 1.6: .481, 1.8: .106, 2.0: -.026},     # measured (zsq_measure.log), se ~ 0.08 in kernel units
         99989: {1.4: .784, 1.5: .699, 1.6: .562}}                            # measured (zsq_measure_P1e5.log), se ~ 0.055
if __name__ == '__main__':
    if CLS == 0:
        us = [1.3, 1.4, 1.5, 1.6, 1.7] if 'fresh' not in sys.argv else [1.35, 1.45, 1.55, 1.65, 1.75]
        N, P, w2n, pred = predict(2000 if 'fresh' not in sys.argv else 4000, us)
        Q = primes_1mod4(2000).astype(float); w = Q ** -0.5
        same = sum(((w[Q % 4 == c]).sum()**2 - (w[Q % 4 == c]**2).sum()) for c in (1, 3))
        print('\nPREDICTION (mixed pairs: %s), ALL odd primes' % MIXED_MODE + ' p <= %d (N = %d): S_k = sum_p (p/k) Jacobi; same-class weight (W_1^2 + W_3^2)/N = %.4f vs (W_1+W_3)^2/N = %.4f; kernel column in units of the same-class weight' % (P, N, same / N, w2n)); print('(old header) p <= %d (N = %d): S_k = sum_p (p/k) Jacobi; prediction uses same-class pairs only: (W_1^2 + W_3^2)/N = %.4f vs (W_1+W_3)^2/N = %.4f; the kernel column is in units of the same-class weight' % (P, N, same / N, w2n))
        for u, k in zip(us, pred): print('   %4.2f   %7.2f   %8.4f   g_pred = %.4f' % (u, P ** (1 - u / 2), k * w2n / (same / N), 1 - w2n * k))
        sys.exit()
    if CLS == 3:
        us = [1.25, 1.35, 1.45, 1.55, 1.65, 1.75]
        N, P, w2n, pred = predict(2000, us)
        print('\nREGISTERED PREDICTION, primes p = 3 mod 4, window m = %d, P = %d (N = %d, W^2/N = %.4f): u, J, kernel_sq_theory, g_pred' % (MEXP, P, N, w2n))
        for u, k in zip(us, pred): print('   %4.2f   %7.2f   %8.4f   g_pred = %.4f' % (u, P ** (1 - u / 2), k, 1 - w2n * k))
        sys.exit()
    if MEXP == 6:
        us = [1.45, 1.55, 1.65, 1.75, 1.85]
        N, P, w2n, pred = predict(1997, us)
        print('\nREGISTERED PREDICTION, window m = 6, P = %d (N = %d, W^2/N = %.4f): u, J, kernel_sq_theory, g_pred = 1 - (W^2/N) kernel' % (P, N, w2n))
        for u, k in zip(us, pred): print('   %4.2f   %7.2f   %8.4f   g_pred = %.4f' % (u, P ** (1 - u / 2), k, 1 - w2n * k))
        sys.exit()
    for P0, tab in exact.items():
        us = sorted(tab)
        N, P, w2n, pred = predict(P0, us)
        print('\nP = %d (N = %d, W^2/N = %.4f):  u   J=P^(1-u/2)   kernel_sq_theory   exact/measured   diff' % (P, N, w2n))
        for u, k in zip(us, pred):
            print('   %4.2f   %7.2f   %8.3f   %8.3f   %+.3f' % (u, P ** (1 - u / 2), k, tab[u], k - tab[u]))
