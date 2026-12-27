"""P3: full-band control. x over ALL integers in (X,2X], u = {Y/x}: no passages at all."""
import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from pl import DM
from lib import PS, detrend, Sfun, Mfun, zgap

Y = int(sys.argv[1]); M = int(sys.argv[2]); tag = sys.argv[3]
X = math.isqrt(Y)
x = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
u = (Y % x) / x                      # {Y/x}, exact integer remainder
N = len(x)
gmin = Y / float(2 * X) ** 3
W = int(1.145 * gmin ** (-1 / 3)) + 2
dmax = 3 * W
c = np.zeros(dmax + 1)
for d in range(1, dmax + 1):
    t = u[d:] - u[:-d]
    c[d] = 2.0 * DM(t, M).sum() / (M * N)
dstar = int(np.argmax(c[1:]) + 1)
w0, w1 = max(1, dstar // 2), min(dmax, (3 * dstar) // 2)
ds = np.arange(w0, w1 + 1)
r = detrend(ds, c)
Xd = np.column_stack([np.ones(len(ds))] + [[1.0 if (d % p == 0 and p < d) else 0.0 for d in ds] for p in PS])
beta, *_ = np.linalg.lstsq(Xd, r, rcond=None)
resid = r - Xd @ beta; s2 = resid @ resid / (len(ds) - Xd.shape[1])
cov = s2 * np.linalg.pinv(Xd.T @ Xd)
S = np.array([Sfun(int(d)) for d in ds]); Mv = np.array([Mfun(int(d)) for d in ds])
GA = np.column_stack([np.ones(len(ds)), -S]); bA, *_ = np.linalg.lstsq(GA, r, rcond=None)
AM = float(Mv @ r / (Mv @ Mv))
rA = r - GA @ bA; rM = r - AM * Mv
isp = np.array([all(int(d) % q for q in range(2, int(int(d)**0.5)+1)) and d > 1 for d in ds])
out = {'Y': Y, 'M': M, 'N': N, 'W': W, 'dstar': dstar, 'window': [int(w0), int(w1)],
       'OD_fullband': float(c.sum()),
       'cp': {str(p): {'c': float(beta[i+1]), 't': float(beta[i+1]/np.sqrt(cov[i+1, i+1]))}
              for i, p in enumerate(PS)},
       'A_reg': float(beta[0]),
       'chi2dof_A': float(rA @ rA / (len(ds)-2)), 'chi2dof_M': float(rM @ rM / (len(ds)-1)),
       'chi2dof_const': float(((r - r.mean()) @ (r - r.mean())) / (len(ds)-1)),
       'kappa_rel': float(bA[1]/bA[0]) if bA[0] else None,
       'prime_comp_z': zgap(r, isp)[0],
       'even_mean': float(r[ds % 2 == 0].mean()),
       'even_se': float(r[ds % 2 == 0].std(ddof=1)/np.sqrt((ds % 2 == 0).sum()))}
print(json.dumps(out, indent=1))
json.dump(out, open(f'ctrl_{tag}.json', 'w'), indent=1)
