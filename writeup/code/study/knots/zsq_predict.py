"""Parameter-free prediction for the complete family of odd squarefree conductors k, weight Phi(k/M), Phi(x) = x^4 exp(-x^2/2),
M = P^u, primes p = 1 mod 4 up to P.  Statistic g = E[S_k^2] / E[N_k], S_k = sum_{p not | k} (p/k).

Exact decomposition (Z twin of the F_q[t] identity):
  Num := sum_{p != p'} sum_{k odd sqfree} Phi(k/M) (pp'/k)
       = sum_{a odd, mu(a) != 0} mu(a) [ E(a^2/M) - E2(2 a^2/M) ],
  E(alpha)  = sum_{b >= 1} Phi(alpha b) Psi(b),      Psi(b)  = S_b^2 - N_b,          S_b  = sum_p (b/p),
  E2(alpha) = sum_{b >= 1} Phi(alpha b) Psi2(b),     Psi2(b) = S'_b^2 - N_b,         S'_b = sum_p (2/p)(b/p)
  (k = a^2 b; b odd <=> all b minus even b = 2b', and (pp'/2) = (2/p)(2/p')).
  For a <= a_split: Poisson in b (chi_D primitive even, Gauss sum sqrt(D), D = pp'):
     E(alpha) = (1/alpha) sum_{l >= 1} sum_{p != p'} (l/pp') Phihat(l/(alpha pp')) / sqrt(pp'),   Phihat(y) = sqrt(2 pi) e^{-z^2/2} (z^4 - 6 z^2 + 3), z = 2 pi y,
     organised by bins in ln(pp'):  B(l, bin) = sum_{p != p', pp' in bin} w_p w_p' (l/p)(l/p'),  w_p = p^{-1/2}  (B2 with the extra (2/p)(2/p')).
  For a > a_split: direct, with Psi(b) tabulated for b <= b_max.
  a_split = 1.35 P^{(u-1)/2}  so that both l and b stay below about 4P.
  Den := N * (4/pi^2) * M * int Phi = N (4/pi^2) M * 3 sqrt(pi/2).
  g - 1 = Num / Den.
Approximations: ln D bins of width 0.05 (kernel at the pair-weighted mean of each bin); pairs with p | a for a > a_split not removed
(relative effect ~ 1/sqrt(N) on the direct part); Phihat cut at z > 7, Phi cut at x > 7.
Output: for each u, Poisson part, direct part, g_pred.  Registered before reading zsq_measure.log.
"""
import sys, os, math, numpy as np
from sympy import mobius

P0 = 50000
MEXP = 4
for _a in list(sys.argv[1:]):
    if _a.startswith('P='): P0 = int(_a[2:]); sys.argv.remove(_a)
for _a in list(sys.argv[1:]):
    if _a.startswith('m='): MEXP = int(_a[2:]); sys.argv.remove(_a)
def primes_1mod4_upto(X):
    s = np.ones(X + 1, dtype=bool); s[:2] = False
    for i in range(2, int(X**0.5) + 1):
        if s[i]: s[i*i::i] = False
    p = np.nonzero(s)[0]; return p[(p % 4 == 1) & (p >= 5)]

Q = primes_1mod4_upto(P0); N = len(Q); P = int(Q[-1]); Qi = [int(q) for q in Q]
w = Q.astype(np.float64) ** -0.5; t = np.log(Q.astype(np.float64)); eps2 = np.where((Q % 8 == 1) | (Q % 8 == 7), 1.0, -1.0)
h = float(os.environ.get('ZSQ_H', 0.05)); t0 = t.min(); nT = int((t.max() - t0) / h) + 2
tb = ((t - t0) / h).astype(int)                      # bin of ln p
nD = 2 * nT - 1                                      # bins of ln D = ln p + ln p (index i+j), length of the self-convolution
_us = [float(a) for a in sys.argv[1:]] or [1.2]
LMAX = int(float(os.environ.get('ZSQ_LFAC', 4.2)) * P ** (2 - min(_us))) + 100   # frequencies l <= LMAX for the Poisson part (need 1.12 D_max/M ~ P^(2-u))
BMAX = int(4.2 * P)                                  # moduli b <= BMAX for the direct part
chi = {}                                             # chi[p] = Legendre table mod p (int8)
for q in Qi:
    tab = np.full(q, -1, dtype=np.int8); tab[0] = 0
    r = (np.arange(1, (q + 1) // 2) ** 2) % q; tab[r] = 1; chi[q] = tab

def legendre_matrix(vals):
    """X[p, v] = (v/p) for the primes p in Q and the integer array vals."""
    X = np.empty((N, len(vals)), dtype=np.int8)
    for i, q in enumerate(Qi): X[i] = chi[q][vals % q]
    return X

print('P = %d, N = %d, nT = %d, LMAX = %d' % (P, N, nT, LMAX), flush=True)

# ---- Psi(b), Psi2(b) for b <= BMAX
bs = np.arange(1, BMAX + 1)
S = np.zeros(BMAX, dtype=np.float64); S2 = np.zeros(BMAX, dtype=np.float64); Nb = np.zeros(BMAX, dtype=np.float64)
for i, q in enumerate(Qi):
    v = chi[q][bs % q].astype(np.float64)
    S += v; S2 += eps2[i] * v; Nb += (v != 0)
Psi = S * S - Nb; Psi2 = S2 * S2 - Nb
print('Psi table done; mean Psi/N for b in [P/2, P]: %.4f, in [2P, 4P]: %.4f' % ((Psi[P // 2:P] / N).mean(), (Psi[2 * P:4 * P] / N).mean()), flush=True)

# ---- B(l, Dbin), B2(l, Dbin) for l <= LMAX, by chunks, via self-convolution of t-histograms
import os
CACHE = os.path.exists('zsq_tables_%d.npz' % P0)
Bt = np.zeros((LMAX + 1, nD), dtype=np.float32); B2t = np.zeros((LMAX + 1, nD), dtype=np.float32)
Dw = np.zeros(nD); Dsum = np.zeros(nD)                 # pair-weighted mean ln D per bin (weights w w')
Hw = np.bincount(tb, weights=w, minlength=nT); Hwt = np.bincount(tb, weights=w * t, minlength=nT)
convw = np.convolve(Hw, Hw); convwt = np.convolve(Hw, Hwt) + np.convolve(Hwt, Hw)
diag_bin = 2 * tb
np.add.at(convw, diag_bin, -w * w); np.add.at(convwt, diag_bin, -2 * w * w * t)
lnD_bin = np.where(convw > 0, convwt / np.where(convw > 0, convw, 1), 2 * t0 + h * (np.arange(nD) + 1))
sqrtD_bin = np.exp(0.5 * lnD_bin); D_bin = np.exp(lnD_bin)
Bm = np.zeros((N, nT)); Bm[np.arange(N), tb] = 1.0
CH = 2000; nfft = 1
while nfft < nD: nfft *= 2
if CACHE:
    _z = np.load('zsq_tables_%d.npz' % P0); Bt = _z['Bt']; B2t = _z['B2t']
for start in (range(1, LMAX + 1, CH) if not CACHE else []):
    ls = np.arange(start, min(start + CH, LMAX + 1))
    X = legendre_matrix(ls).astype(np.float64)               # (N, ch)
    Xw = X * w[:, None]
    H1 = Bm.T @ Xw                                           # (nT, ch)
    H2 = Bm.T @ (Xw * eps2[:, None])
    F1 = np.fft.rfft(H1, n=nfft, axis=0); F2 = np.fft.rfft(H2, n=nfft, axis=0)
    C1 = np.fft.irfft(F1 * F1, n=nfft, axis=0)[:nD]          # (nD, ch)
    C2 = np.fft.irfft(F2 * F2, n=nfft, axis=0)[:nD]
    # diagonal p = p' removal: sum_p w_p^2 [(l/p) != 0] at bin 2 tb  (same for the eps2 version since eps2^2 = 1)
    dg = Bm[:, :].T  # unused placeholder
    D1 = np.zeros((nD, len(ls)))
    nz = (X != 0).astype(np.float64) * (w * w)[:, None]
    np.add.at(D1, diag_bin, nz)
    Bt[ls, :] = (C1 - D1).T.astype(np.float32); B2t[ls, :] = (C2 - D1).T.astype(np.float32)
    if start % 20000 == 1: print('  B tables: l up to %d' % ls[-1], flush=True)
np.savez_compressed('zsq_tables_%d.npz' % P0, Bt=Bt, B2t=B2t, Psi=Psi, Psi2=Psi2, lnD_bin=lnD_bin)
print('B tables done; check l = 1: sum_bins B(1,.) = %.3f vs (sum w)^2 - sum w^2 = %.3f' % (Bt[1].sum(), w.sum()**2 - (w * w).sum()), flush=True)

def phihat(y):
    # Fourier transform of x^MEXP e^{-x^2/2}: i^m (d/dz)^m sqrt(2 pi) e^{-z^2/2} = i^m He_m(z) (-1)^m ... ; m = 4: +(z^4-6z^2+3), m = 6: -(z^6-15z^4+45z^2-15)
    z = 2 * math.pi * y
    out = np.zeros_like(z); m = z < 7.5
    zz = z[m]
    if MEXP == 4: out[m] = math.sqrt(2 * math.pi) * np.exp(-zz * zz / 2) * (zz**4 - 6 * zz**2 + 3)
    elif MEXP == 6: out[m] = -math.sqrt(2 * math.pi) * np.exp(-zz * zz / 2) * (zz**6 - 15 * zz**4 + 45 * zz**2 - 15)
    else: raise ValueError
    return out

def Phi(x):
    out = np.zeros_like(x); m = x < 7.5
    out[m] = x[m]**MEXP * np.exp(-x[m]**2 / 2); return out
INTPHI = {4: 3 * math.sqrt(math.pi / 2), 6: 15 * math.sqrt(math.pi / 2)}[MEXP]   # int_0^inf Phi

def E_poisson(alpha, table):
    """(1/alpha) sum_{l>=1} sum_bin table(l, bin) Phihat(l/(alpha D_bin));  table(l, bin) = sum_{p != p', pp' in bin} (pp')^(-1/2) (l/pp')."""
    lmax = min(LMAX, int(1.12 * alpha * D_bin.max()) + 1)     # z < 7 <=> y < 1.114
    tot = 0.0
    for start in range(1, lmax + 1, 20000):
        ls = np.arange(start, min(start + 20000, lmax + 1))
        Y = ls[:, None] / (alpha * D_bin[None, :])
        K = phihat(Y)                                   # the table already carries w_p w_p' = (pp')^(-1/2)
        tot += float((table[ls, :].astype(np.float64) * K).sum())
    return tot / alpha

def E_direct(alpha, psi):
    bmax = min(BMAX, int(7.0 / alpha) + 1)
    b = np.arange(1, bmax + 1)
    return float((Phi(alpha * b) * psi[:bmax]).sum())

def predict(u, fac=1.35):
    M = P ** u; a_split = max(1, int(fac * P ** ((u - 1) / 2)))
    pois = 0.0; direct = 0.0
    for a in range(1, a_split + 1, 2):
        mu = mobius(a)
        if mu == 0: continue
        pois += mu * (E_poisson(a * a / M, Bt) - E_poisson(2 * a * a / M, B2t))
    amax = int(math.sqrt(7.0 * M)) + 1
    for a in range(a_split + 1 if a_split % 2 == 0 else a_split + 2, amax + 1, 2):
        mu = mobius(a)
        if mu == 0: continue
        direct += mu * (E_direct(a * a / M, Psi) - E_direct(2 * a * a / M, Psi2))
    den = N * (4 / math.pi**2) * M * INTPHI
    return a_split, pois / den, direct / den

if __name__ == '__main__':
    us = [float(x) for x in sys.argv[1:]] or [1.2, 1.4, 1.6, 1.8, 2.0, 2.2, 2.4]
    W2N = w.sum()**2 / N
    print('window exponent m = %d; W^2/N = %.4f;  g_pred = 1 + poisson + direct' % (MEXP, W2N), flush=True)
    print('%5s %7s %10s %10s %10s %10s | %7s %10s %10s %10s' % ('u', 'a_split', 'poisson', 'direct', 'g_pred', 'Phi_pred', 'a_split2', 'poisson2', 'direct2', 'g_pred2'), flush=True)
    for u in us:
        a_split, po, di = predict(u, 1.35); a2, po2, di2 = predict(u, 2.5)
        print('%5.2f %7d %10.4f %10.4f %10.4f %10.3f | %7d %10.4f %10.4f %10.4f' % (u, a_split, po, di, 1 + po + di, -(po + di) / W2N, a2, po2, di2, 1 + po2 + di2), flush=True)
