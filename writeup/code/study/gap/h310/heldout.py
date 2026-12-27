import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from narrow import narrow_u
from oct import absT2

rng = np.random.default_rng(310)
Y = int(rng.integers(10**11, 2 * 10**11))
x0 = math.isqrt(Y); c = Y - x0 * x0
print('held-out Y = %d   c/x0 = %.4f' % (Y, c / x0))
d = narrow_u(Y); u = d['u']; N = len(u)
print('|N| = %d  npass = %d  narrow = %d' % (N, d['npass'], d['nnarrow']))

# H1 cumulative
tot = sum(absT2(u, m) for m in range(1, 2001))
Rc = tot / (2000 * N)
print('H1  R_cum(2000) = %.4f' % Rc)

# H4/H5 per-m detail to 256
kn = np.unique(d['k_of_x'])
Rm, frac = [], []
for m in range(1, 257):
    Rm.append(absT2(u, m) / N)
    frac.append(float(np.isin(d['k_of_x'], [k for k in kn if m % int(k) == 0]).mean()))
Rm = np.array(Rm); frac = np.array(frac)
def corr(a, b):
    a = a - a.mean(); b = b - b.mean()
    return float((a * b).sum() / np.sqrt((a * a).sum() * (b * b).sum()))
print('H4  max R_m (m<=256) = %.3f   at m = %d' % (Rm.max(), int(Rm.argmax()) + 1))
print('H5  rho(R_m, frac) = %+.4f' % corr(Rm, frac))

# H2/H3 octaves
J = int(math.ceil(math.log2(8 * N))); rows = []
print(' %-9s %-5s %-8s %-8s %-7s %s' % ('M', 'n', 'R_oct', 'band', 'M/|N|', 'verdict'))
for e in range(1, J + 1):
    M = 2 ** e; lo, hi = M // 2 + 1, M; L = hi - lo + 1
    ms = np.arange(lo, hi + 1) if L <= 64 else np.unique(rng.integers(lo, hi + 1, 64))
    v = np.array([absT2(u, int(m)) for m in ms]) / N
    n = len(ms); R = float(v.mean()); half = 4 * 1.4 / math.sqrt(n)
    tag = ''
    if n >= 64 and M <= N / 8:
        tag = 'H2 ok' if abs(R - 1.4) <= half else 'H2 FAIL'
    if M >= 2 * N:
        tag = 'H3 ok' if 0.70 <= R <= 1.35 else 'H3 FAIL'
    rows.append(dict(M=M, n=n, R=R, Rmax=float(v.max()), MoverN=M / N, tag=tag))
    print(' %-9d %-5d %-8.4f %-8.2f %-7.3g %s' % (M, n, R, half, M / N, tag))
json.dump(dict(Y=Y, c_over_x0=c / x0, N=N, R_cum_2000=Rc, maxRm=float(Rm.max()),
               argmax=int(Rm.argmax()) + 1, rho_frac=corr(Rm, frac), octaves=rows),
          open('heldout.json', 'w'), indent=1)
