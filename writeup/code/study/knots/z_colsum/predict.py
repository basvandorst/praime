# predict.py profile.npz M a b : predicted f for cell [aM, bM) from the variance-ratio profile V(r), r = k/x_c, of another cell (scale-free hypothesis).
# Uses only the primes of the cell (counts), the window, the exact kernel law and the profile: no Legendre symbols of the test cell.
import sys, math, numpy as np; from sympy import primerange
sys.path.insert(0, '/home/bas/praime/writeup/code/study/knots'); from kern_m import build
pr = np.load(sys.argv[1]); rb = pr['rb']; V = pr['V']; se = pr['se']; rc = pr['rc']
M = float(sys.argv[2]); a = float(sys.argv[3]); b = float(sys.argv[4])
Q = np.array([p for p in primerange(int(a * M), int(b * M) + 1) if p % 4 == 1 and a * M <= p < b * M], dtype=float); N = len(Q); xc = math.sqrt(a * b) * M
KMAX = int(7.5 * M) + 1; k = np.arange(1, KMAX + 1); sq = np.ones(KMAX, dtype=bool)
for d in range(2, math.isqrt(KMAX) + 1): sq[d * d - 1::d * d] = False
k = k[sq & (k % 2 == 1)].astype(float); w = (k / M) ** 4 * np.exp(-(k / M) ** 2 / 2); Den = w.sum()
P = N - sum((k % p == 0) for p in Q)
# bin index of r = k/xc in the profile bins (bins with < 5 moduli were dropped in the profile; map by centre)
r = k / xc; idx = np.searchsorted(rb, r, side='right') - 1
# build per-bin V and se arrays aligned to rb bins (missing bins -> 0 with se 0)
Vb = np.zeros(len(rb) - 1); Sb = np.zeros(len(rb) - 1)
for c, v, s in zip(rc, V, se):
    j = np.searchsorted(rb, c, side='right') - 1; Vb[j] = v; Sb[j] = s
idx = np.clip(idx, 0, len(rb) - 2)
A = (w * P * Vb[idx]).sum() / Den
dA = math.sqrt(sum(((w * P)[idx == j].sum() / Den) ** 2 * Sb[j] ** 2 for j in range(len(rb) - 1)))
D = np.outer(Q, Q); np.fill_diagonal(D, 0.0); Dm = D[D > 0]; W2 = (Dm ** -0.5).sum(); K = build(4); kern = -(Dm ** -0.5 * K['Ks'](np.sqrt(Dm / M))).sum()
print('cell [%g,%g) M=%g N=%d x_c=%.1f Den=%.2f W2=%.4f kernel=%+.4f (-kern/W2 = %+.4f = random-column value)' % (a, b, M, N, xc, Den, W2, kern, -kern / W2))
print('profile-transfer prediction: A = %+.4f +- %.4f  ->  f_pred = %+.4f +- %.4f   (kernel law: 0; random columns: %+.4f)' % (A, dA, (A - kern) / W2, dA / W2, -kern / W2))
# which r-bins carry the predicted A
contrib = [((w * P)[idx == j].sum() / Den * Vb[j] / W2, rb[j], rb[j + 1]) for j in range(len(rb) - 1)]
contrib = [c for c in contrib if abs(c[0]) > 0.01]
print('bins with |contribution| > 0.01 kernel units:', ', '.join('[%.2f,%.2f): %+.3f' % (lo, hi, c) for c, lo, hi in contrib))
