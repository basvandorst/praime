# Per-bin USp prediction vs data for the near-field construction. Usage: usp_bins.py <Pbar> <decomp.npz> <zeros glob or ->
# Model: for each modulus m, conductors |D| = m (parity a1) and 4m (a2), independent USp processes with exact unfolding (usp_twopoint.model).
# Data: Zone (one-level), Var(Zall) (total), and, from the per-L zero lists, Var1, Var2, Cov12.
import numpy as np, math, sys, glob
sys.argv_backup = list(sys.argv)
Pbar = float(sys.argv[1]); dec = sys.argv[2]; zglob = sys.argv[3] if len(sys.argv) > 3 else '-'
sys.argv = [sys.argv[0], str(Pbar), '80']
import usp_twopoint as U
h = U.h
d = np.load(dec); m = d['m']; Zone = d['Zone']; Zall = d['Zall']; S = d['S']
diag = 273.18022 if Pbar < 20000 else float(np.load(sys.argv_backup[4])['diag_W']) if len(sys.argv_backup) > 4 else None
pi_cell = 334.0 if Pbar < 20000 else float(sys.argv_backup[5]) if len(sys.argv_backup) > 5 else None
unit = pi_cell / Pbar
def Uk(x): return x / diag / unit
# model on a log-q grid
qs = np.exp(np.linspace(math.log(3000), math.log(700000), 40))
tab = {a: np.array([U.model(q, a) for q in qs]) for a in (0, 1)}   # columns: one, var, mean
def interp(q, a, col): return np.interp(math.log(q), np.log(qs), tab[a][:, col])
one_m = np.zeros(len(m)); var_m = np.zeros(len(m)); mean_m = np.zeros(len(m))
for i, mm in enumerate(m):
    mm = int(mm); a1 = 0 if mm % 4 == 1 else 1; a2 = 1 - a1
    one_m[i] = 0.5*(interp(mm, a1, 0) + interp(4*mm, a2, 0))
    var_m[i] = interp(mm, a1, 1) + interp(4*mm, a2, 1)
    mean_m[i] = -(interp(mm, a1, 2) + interp(4*mm, a2, 2))
two_m = var_m - one_m
# per-L data from zero lists
have = False
if zglob != '-':
    Z = {}
    for f in sorted(glob.glob(zglob)):
        z = np.load(f, allow_pickle=True)
        for mm, z1, z2 in zip(z['m'], z['Z1'], z['Z2']): Z[int(mm)] = (z1, z2)
    V1 = np.full(len(m), np.nan); V2 = np.full(len(m), np.nan)
    for i, mm in enumerate(m):
        if int(mm) in Z:
            z1, z2 = Z[int(mm)]
            V1[i] = -(h(z1).sum() if len(z1) else 0.0); V2[i] = -(h(z2).sum() if len(z2) else 0.0)
    have = True
r = m / Pbar
edges = [0.3,0.4,0.5,0.7,0.9,1.1,1.4,1.8,2.2,2.8,3.5,4.5,5.5,7.0]
print('Pbar %.0f diag %.3f unit %.5f ; kernel units' % (Pbar, diag, unit))
print('bin          n | data: one  two  total | USp: one  two  total | data-USp: one two total | tau(m) tau(4m)')
rows = []
for a, b in zip(edges[:-1], edges[1:]):
    s = (r >= a) & (r < b); n = s.sum()
    if n == 0: continue
    d_one = Uk(Zone[s].mean()); zc = Zall[s] - Zall[s].mean(); d_two = Uk((zc**2).mean() - Zone[s].mean()); d_tot = Uk((S[s]**2).mean() - diag)
    u_one = Uk(one_m[s].mean()); u_two = Uk(two_m[s].mean()); u_tot = Uk(var_m[s].mean() + mean_m[s].mean()**2 - diag)
    rng = np.random.default_rng(2); tw = []
    for _ in range(200):
        ii = rng.integers(0, n, n); za = Zall[s][ii]; tw.append(Uk(((za - za.mean())**2).mean() - Zone[s][ii].mean()))
    mq = m[s].mean(); t1 = math.log(Pbar)/math.log(mq/np.pi); t2 = math.log(Pbar)/math.log(4*mq/np.pi)
    line = '[%4.2f,%4.2f) %5d | %6.2f %6.2f (%4.2f) %6.2f | %6.2f %6.2f %6.2f | %6.2f %6.2f %6.2f | %.3f %.3f' % (a, b, n, d_one, d_two, np.std(tw), d_tot, u_one, u_two, u_tot, d_one-u_one, d_two-u_two, d_tot-u_tot, t1, t2)
    if have:
        ok = s & ~np.isnan(V1); v1 = V1[ok]; v2 = V2[ok]
        c = np.cov(v1, v2)
        # model per-L variances
        mm_ = m[ok]
        line += ' | per-L data Var1 %.2f Var2 %.2f Cov %.2f (units: %.2f %.2f %.2f)' % (c[0,0], c[1,1], c[0,1], Uk(c[0,0]), Uk(c[1,1]), Uk(2*c[0,1]))
    print(line)
s = (r >= 2.2) & (r < 7)
zc = Zall[s] - Zall[s].mean()
print('baseline [2.2,7): data one %.2f two %.2f total %.2f | USp one %.2f two %.2f total %.2f' % (Uk(Zone[s].mean()), Uk((zc**2).mean() - Zone[s].mean()), Uk((S[s]**2).mean() - diag), Uk(one_m[s].mean()), Uk(two_m[s].mean()), Uk(var_m[s].mean() + mean_m[s].mean()**2 - diag)))
if have:
    ok = s & ~np.isnan(V1); c = np.cov(V1[ok], V2[ok]); print('baseline per-L: Var1 %.2f Var2 %.2f Cov %.2f units' % (Uk(c[0,0]), Uk(c[1,1]), Uk(2*c[0,1])))
