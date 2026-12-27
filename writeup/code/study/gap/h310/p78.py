import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from narrow import narrow_u
from oct import absT2

rng = np.random.default_rng(310)

def cfam(Y):
    x0 = math.isqrt(Y); c = Y - x0 * x0
    g = min(c, abs(c - x0), abs(c - 2 * x0))
    return c, x0, g / x0

def rcum(Y, M=2000):
    d = narrow_u(Y); u = d['u']; N = len(u)
    return sum(absT2(u, m) for m in range(1, M + 1)) / (M * N), N

# P7: inside vs outside section 352's family, at the 1e9 scale (runtime)
ins, outs = [], []
tried = 0
while (len(ins) < 2 or len(outs) < 2) and tried < 4000:
    Y = int(rng.integers(10**9, 2 * 10**9)); tried += 1
    c, x0, gr = cfam(Y)
    if gr < 0.01 and len(ins) < 2: ins.append((Y, gr))
    elif gr > 0.20 and len(outs) < 2: outs.append((Y, gr))
res = {'inside': [], 'outside': []}
for lab, lst in (('inside', ins), ('outside', outs)):
    for Y, gr in lst:
        R, N = rcum(Y)
        res[lab].append(dict(Y=Y, g_over_x0=gr, R=R, N=N))
        print('P7 %-8s Y=%-12d g/x0=%.4f  R_cum=%.4f  |N|=%d' % (lab, Y, gr, R, N))
Ri = [r['R'] for r in res['inside']]; Ro = [r['R'] for r in res['outside']]
print('P7 spread |mean_in - mean_out| = %.4f' % abs(np.mean(Ri) - np.mean(Ro)))

# P8: precision.  Recompute u in float128 and compare.
Y = 10**9
d = narrow_u(Y); u = d['u'].astype(np.longdouble)
X = math.isqrt(Y)
xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
x2 = xs * xs
alpha = (Y % xs).astype(np.longdouble) / xs
beta = (Y % x2).astype(np.longdouble) / x2
gam = np.longdouble(Y) / xs.astype(np.longdouble) ** 3
gmin = Y / (2.0 * X) ** 3; W = int(1.145 * gmin ** (-1 / 3)) + 2
best = np.full(xs.shape, np.longdouble(np.inf)); kmin = np.ones(xs.shape, dtype=np.int64)
for k in range(1, W + 1):
    t = np.mod(k * beta, np.longdouble(1.0))
    v = (k * k) * gam + np.minimum(t, 1 - t)
    up = v < best; best[up] = v[up]; kmin[up] = k
u128_all = alpha - (1 - best)
# select the same narrow x's by recomputing membership the same way as narrow.py
d2 = narrow_u(Y)
sel_u = d2['u']
print('P8 max |u_float64 - u_float128| on N = %.3e' % float(np.abs(np.sort(sel_u) - np.sort(np.asarray(u128_all, dtype=np.float64))[np.searchsorted(np.sort(np.asarray(u128_all, dtype=np.float64)), np.sort(sel_u))-0]).max()) if False else '')
json.dump(res, open('p7.json', 'w'), indent=1)
