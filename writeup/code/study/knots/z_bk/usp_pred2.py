# Stratified subsample of odd squarefree moduli for M = 42322 (Pbar 23246) and the USp prediction per bin (written before any zero is computed).
import numpy as np, math, sys
Pbar = 23246.0
sys.argv = [sys.argv[0], str(Pbar), '80']
import usp_twopoint as U
e = np.load('prime_side_sig0.25.npz'); ms = e['ms']; diag = float(e['diag_W']); pi_cell = float(e['Ws'].sum()); unit = pi_cell / Pbar
# squarefree filter
sf = np.ones(len(ms), bool)
for d in range(3, math.isqrt(int(ms.max())) + 1, 2): sf[ms % (d*d) == 0] = False
ms = ms[sf]
r = ms / Pbar
edges = [0.3,0.4,0.5,0.7,0.9,1.1,1.4,1.8,2.2,2.8,3.5,4.5,5.5,7.0]
quota = {(0.3,0.4):150,(0.4,0.5):150,(0.5,0.7):300,(0.7,0.9):300,(0.9,1.1):300,(1.1,1.4):900,(1.4,1.8):900,(1.8,2.2):900,(2.2,2.8):450,(2.8,3.5):450,(3.5,4.5):450,(4.5,5.5):450,(5.5,7.0):450}
rng = np.random.default_rng(42322); sel = []
for (a, b), n in quota.items():
    idx = np.nonzero((r >= a) & (r < b))[0]; sel.append(rng.choice(idx, size=min(n, len(idx)), replace=False))
sel = np.sort(np.concatenate(sel)); msel = ms[sel]
np.save('subsample_m.npy', msel); print('subsample', len(msel), 'moduli; diag %.3f pi_cell %.0f unit %.5f' % (diag, pi_cell, unit))
qs = np.exp(np.linspace(math.log(6000), math.log(800000), 40))
tab = {a: np.array([U.model(q, a) for q in qs]) for a in (0, 1)}
def interp(q, a, col): return np.interp(math.log(q), np.log(qs), tab[a][:, col])
def Uk(x): return x / diag / unit
print('bin          n_sub | USp: one  two  total | tau(m) tau(4m)')
rs = msel / Pbar
for a, b in zip(edges[:-1], edges[1:]):
    s = (rs >= a) & (rs < b); n = s.sum()
    one = []; two = []; tot = []
    for mm in msel[s]:
        mm = int(mm); a1 = 0 if mm % 4 == 1 else 1; a2 = 1 - a1
        o = 0.5*(interp(mm, a1, 0) + interp(4*mm, a2, 0)); v = interp(mm, a1, 1) + interp(4*mm, a2, 1); mu = -(interp(mm, a1, 2) + interp(4*mm, a2, 2))
        one.append(o); two.append(v - o); tot.append(v + mu**2 - diag)
    mq = msel[s].mean(); t1 = math.log(Pbar)/math.log(mq/np.pi); t2 = math.log(Pbar)/math.log(4*mq/np.pi)
    print('[%4.2f,%4.2f) %5d | %6.2f %6.2f %6.2f | %.3f %.3f' % (a, b, n, Uk(np.mean(one)), Uk(np.mean(two)), Uk(np.mean(tot)), t1, t2))
s = (rs >= 2.2) & (rs < 7)
one = []; two = []
for mm in msel[s]:
    mm = int(mm); a1 = 0 if mm % 4 == 1 else 1; a2 = 1 - a1
    o = 0.5*(interp(mm, a1, 0) + interp(4*mm, a2, 0)); v = interp(mm, a1, 1) + interp(4*mm, a2, 1); one.append(o); two.append(v - o)
print('baseline [2.2,7) USp: one %.2f two %.2f' % (Uk(np.mean(one)), Uk(np.mean(two))))
