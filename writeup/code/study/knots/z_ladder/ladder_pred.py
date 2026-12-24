# Combine: data ladder (mside.npz) and RMT saturation table (rmt_sat npz) -> T'_a prediction vs measurement.
import sys, math, numpy as np; from sympy import mobius
M = float(sys.argv[1]); dat = np.load(sys.argv[2]); rm = np.load(sys.argv[3]); rows = np.load(sys.argv[4])   # rows.npy from mside.py: a, mu, (H-mf)/DW2, C'/DW2, T', preds...
DW2 = float(sys.argv[5])
mm, S, PI, m0 = dat['mm'], dat['S'].astype(float), dat['PI'].astype(float), dat['m0']
Phi = lambda x: x ** 4 * np.exp(-x * x / 2)
issq = np.zeros(int(mm.max()) + 1, dtype=bool); issq[np.arange(1, math.isqrt(int(mm.max())) + 1) ** 2] = True; nonsq = ~issq[mm]
lq = np.log(rm['qs']); D0, D1 = rm['D0'], rm['D1']
def D(q, a):
    return np.interp(np.log(q), lq, D0 if a == 0 else D1)
par1 = (m0 % 4 == 3).astype(int)            # (./m0) = chi_{-m0} odd when m0 = 3 mod 4; conductor m0
sat = 0.25 * (np.where(par1 == 0, D(m0, 0), D(m0, 1)) + np.where(par1 == 0, D(4 * m0, 1), D(4 * m0, 0)))   # E_RMT[S_m^2 - pi_m]
E2 = S ** 2 - PI
print('%4s %3s | %10s %10s %10s | %10s %10s | %8s' % ('a', 'mu', '(H-mf)/DW2', "C'/DW2", "T'_a data", 'sat/DW2', "T'_a RMT", 'ratio'))
cumd = cump = 0.0
for r in rows:
    a = int(r[0]); mu = int(mobius(a)); w = Phi(a * a * mm / M) * nonsq
    pred = (w * sat).sum() / DW2; hmf = (w * E2).sum() / DW2
    cumd += mu * r[4]; cump += mu * pred
    print('%4d %3d | %10.4f %10.4f %10.4f | %10.4f %10.4f | %8.3f   cum data %.3f  cum RMT %.3f' % (a, mu, hmf, r[3], r[4], pred, pred, pred / r[4] if r[4] else float('nan'), cumd, cump))
# per-m profile: data vs RMT in log-m bins (nonsquare odd m), both relative to sum pi
edges = np.exp(np.linspace(math.log(3), math.log(mm.max()), 25)); Pbar = float(dat['Q'].mean()); logP = math.log(Pbar)
print('\nprofile: <delta> data vs RMT saturation, by modulus bin (weights pi_m); u = log Pbar / log m_mid')
for i in range(len(edges) - 1):
    sel = nonsq & (mm >= edges[i]) & (mm < edges[i + 1])
    if sel.sum() == 0: continue
    print('  m in [%7.0f, %7.0f)  u=%.3f  data %+.4f  RMT %+.4f  n=%d' % (edges[i], edges[i + 1], logP / math.log(math.sqrt(edges[i] * edges[i + 1])), E2[sel].sum() / PI[sel].sum(), sat[sel].sum() / PI[sel].sum(), sel.sum()))
