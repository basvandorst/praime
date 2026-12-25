import sys, math, numpy as np
from math import gcd
sys.argv = ['x', '1e7', '1']
src = open('hullmodel.py').read()
exec(src.split('# ---------- Pbar(lambda) on a grid')[0])
exec('# ---------- exact indicator F_v' + src.split('# ---------- exact indicator F_v')[1].split('rows = []')[0])
def hull_dirs(Y):
    z = Y ** BETA; A = Y ** 0.5
    a = np.arange(int(math.floor(z)) + 1, int(math.floor(A)) + 1, dtype=np.int64); b = (Y // a) + 1
    hull = []
    for pt in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (pt[1] - o[1]) - (q[1] - o[1]) * (pt[0] - o[0]) <= 0: hull.pop()
            else: break
        hull.append(pt)
    ds = {}
    for (a1, b1), (a2, b2) in zip(hull[:-1], hull[1:]):
        dq = a2 - a1; dp = b1 - b2; g = gcd(dq, dp); ds[(dq // g, dp // g)] = (a1, a2)
    return ds
dset = {v: i for i, v in enumerate(dirs)}
pg = (np.arange(NPHI) + 0.5) / NPHI
lam0 = 2 * Nn ** 1.5 / math.sqrt(Y0 + 1)
Pv = np.array([np.mean([f_exact(l, s, ph, n) for ph in pg]) for l, s, n in zip(lam0, S, Nn)])
rng = np.random.default_rng(5); Ys = Y0 + rng.integers(0, int(200 * math.sqrt(Y0)), 40)
Fsum = np.zeros(D); notin = 0; F0edge = 0; F1noedge = 0; ne = 0
for Y in Ys:
    Y = int(Y); Y1 = Y + 1
    ed = hull_dirs(Y); ne += len(ed)
    Fv = np.array([F_exact(int(q), int(p), int(pb), int(n), Y1) for q, p, pb, n in zip(Q, Pp, PBAR_, Nn)])
    Fsum += Fv
    for v in ed:
        if v not in dset: notin += 1
        elif Fv[dset[v]] == 0: F0edge += 1
    for i in np.where(Fv == 1)[0]:
        if dirs[i] not in ed: F1noedge += 1
print('edges per Y', ne / len(Ys), 'not in set', notin / len(Ys), 'edge but F=0', F0edge / len(Ys), 'F=1 not edge', F1noedge / len(Ys))
EF = Fsum / len(Ys)
print('sum E F', EF.sum(), 'sum P_v', Pv.sum())
bins = [0, 0.3, 0.6, 1, 1.5, 2, 3, 4, 6, 10, 20, 40]
for lo, hi in zip(bins[:-1], bins[1:]):
    m = (lam0 >= lo) & (lam0 < hi)
    if m.sum(): print(f"lambda [{lo},{hi}): dirs {m.sum():4d}  mean F {EF[m].mean():.4f}  mean P {Pv[m].mean():.4f}  diff*dirs {(EF[m]-Pv[m]).sum():+.2f}")
for qq in [1, 2, 3]:
    m = Q == qq; print('q =', qq, 'dirs', m.sum(), 'sum EF', EF[m].sum().round(2), 'sum P', Pv[m].sum().round(2))
m = Q >= 4; print('q>=4 dirs', m.sum(), 'sum EF', EF[m].sum().round(2), 'sum P', Pv[m].sum().round(2))
