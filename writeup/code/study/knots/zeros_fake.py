# Does the self-dual anomaly come from the MEAN DENSITY of zeros alone? Replace the true zeros of each L-function by the smooth positions
# gamma_n with N+(gamma_n) = n - 1/2, N+(T) = (T/2pi) log(q T/(2 pi e)) + 1/8, and recompute the weighted prime sums and the pair term.
import sys, math, numpy as np; from scipy.optimize import brentq
npz = sys.argv[1]; X0 = float(sys.argv[2]); S_ = float(sys.argv[3]); shift = float(sys.argv[4]) if len(sys.argv) > 4 else 0.5
dat = np.load(npz, allow_pickle=True); k = dat['k']; Z1 = dat['Z1']; Z2 = dat['Z2']; T = float(dat['T']); M = float(dat['M'])
ef = np.load(npz.replace('.npz', '_ef_X%d.npz' % int(X0))); S_ex = ef['S_ex']; c = ef['c']; w = ef['w']; Den = w.sum(); y0 = math.log(X0); A = S_ * math.sqrt(2 * math.pi)
def smooth_zeros(q, T):
    N = lambda t: (t / (2 * math.pi)) * math.log(q * t / (2 * math.pi * math.e)) + 0.125
    out = []; n = 1
    while True:
        tgt = n - shift
        if N(T) < tgt: break
        out.append(brentq(lambda t: N(t) - tgt, 1e-6, T)); n += 1
    return np.array(out)
def zsum(z): return -A * 2 * (np.cos(z * y0) * np.exp(-z * z * S_ * S_ / 2)).sum()
Zf = np.zeros(len(k)); Zt = np.zeros(len(k)); n1 = n2 = 0
for i, kk in enumerate(k):
    q1 = int(kk); q2 = 4 * int(kk)
    f1 = smooth_zeros(q1, T); f2 = smooth_zeros(q2, T); Zf[i] = 0.5 * (zsum(f1) + zsum(f2)); Zt[i] = 0.5 * (zsum(Z1[i]) + zsum(Z2[i]))
    n1 += len(f1) - len(Z1[i]); n2 += len(f2) - len(Z2[i])
E = lambda x: (w * x).sum() / Den
S_f = Zf + c; S_t = Zt + c
print('X0 = %.0f (X0/M = %.3f), shift %.2f: zero-count difference smooth - true: %+.3f per L (L1), %+.3f (L2)' % (X0, X0 / M, shift, n1 / len(k), n2 / len(k)))
print('  E[S^2]: exact %.4f  true zeros %.4f  smooth zeros %.4f ;  E[S]: %.4f %.4f %.4f ;  Var: %.4f %.4f %.4f' % (E(S_ex ** 2), E(S_t ** 2), E(S_f ** 2), E(S_ex), E(S_t), E(S_f), E(S_ex ** 2) - E(S_ex) ** 2, E(S_t ** 2) - E(S_t) ** 2, E(S_f ** 2) - E(S_f) ** 2))
print('  E[Z]: true %.4f smooth %.4f ; E[Z^2]: true %.4f smooth %.4f ; corr(Z_true, Z_smooth) = %.3f' % (E(Zt), E(Zf), E(Zt ** 2), E(Zf ** 2), np.corrcoef(Zt, Zf)[0, 1]))
