"""P1, P2, P4, P5, P6 at one Y.  Usage: main.py Y M tag"""
import sys, json
import numpy as np
sys.path.insert(0, '.')
from pl import perx, narrow_set, DM
from lib import PS, detrend, Sfun, Mfun, legendre, zgap

Y = int(sys.argv[1]); M = int(sys.argv[2]); tag = sys.argv[3]
D = perx(Y); x, u = narrow_set(D)
N = len(x); lo, hi = int(x.min()), int(x.max())
pos = np.full(hi - lo + 1, -1, dtype=np.int64); pos[x - lo] = np.arange(N)

dmax = int(3.0 * D['W'])
c = np.zeros(dmax + 1); npair = np.zeros(dmax + 1, dtype=np.int64)
cnear = np.zeros(dmax + 1); nnear = np.zeros(dmax + 1, dtype=np.int64)
exact = np.zeros(dmax + 1, dtype=np.int64)
for d in range(1, dmax + 1):
    xp = x + d; ok = xp <= hi
    idx = np.full(N, -1, dtype=np.int64); idx[ok] = pos[xp[ok] - lo]
    sel = idx >= 0
    if not sel.any(): continue
    t = u[idx[sel]] - u[sel]
    c[d] = 2.0 * DM(t, M).sum() / (M * N); npair[d] = int(sel.sum())
    th = t - np.rint(t); nm = np.abs(th) < 1.0 / M
    cnear[d] = 2.0 * DM(t[nm], M).sum() / (M * N); nnear[d] = int(nm.sum())
    xs = x[sel]; n = xs * (xs + d)
    exact[d] = int((np.mod(np.int64(Y) * d, n) == 0).sum())

dstar = int(np.argmax(c[1:]) + 1)
w0, w1 = max(1, dstar // 2), min(dmax, (3 * dstar) // 2)
ds = np.arange(w0, w1 + 1)
res = {'Y': Y, 'M': M, 'N': N, 'W': int(D['W']), 'dstar': dstar,
       'window': [int(w0), int(w1)], 'nd': int(len(ds)),
       'ell': float(N / D['narrow'].sum()), 'OD': float(c.sum())}
r = detrend(ds, c); rq = detrend(ds, c, 'quad')

# ---- P1(a): residue bias of N mod p
res['P1a'] = {}
for p in PS:
    cnt = np.bincount(x % p, minlength=p).astype(float)
    dev = float(np.max(np.abs(cnt / (N / p) - 1.0))); thr = 4.0 / np.sqrt(N / p)
    res['P1a'][p] = {'maxdev': dev, 'thr4se': float(thr), 'ok': bool(dev < thr)}
# ---- P1(b): pair-count class gap
res['P1b'] = {}
npw = npair[ds].astype(float)
for p in PS:
    m = np.array([d % p == 0 and p < d for d in ds])
    if m.sum() >= 2 and (~m).sum() >= 2:
        z, na, nb = zgap(npw, m); res['P1b'][p] = {'z': z, 'n_in': na, 'n_out': nb}
# ---- P2: exact hits
res['P2'] = {'tot': int(exact[ds].sum()), 'per_d': float(exact[ds].mean())}
if exact[ds].sum() > 0:
    for p in (2, 3, 13):
        m = np.array([d % p == 0 and p < d for d in ds])
        if m.sum() and (~m).sum():
            res['P2'][f'ratio_p{p}'] = float(exact[ds][m].mean() / max(exact[ds][~m].mean(), 1e-12))
# ---- per-prime regression (reproducing 359)
Xd = np.column_stack([np.ones(len(ds))] + [[1.0 if (d % p == 0 and p < d) else 0.0 for d in ds] for p in PS])
beta, *_ = np.linalg.lstsq(Xd, r, rcond=None)
resid = r - Xd @ beta; s2 = resid @ resid / (len(ds) - Xd.shape[1])
cov = s2 * np.linalg.pinv(Xd.T @ Xd)
res['cp'] = {str(p): {'c': float(beta[i+1]), 't': float(beta[i+1]/np.sqrt(cov[i+1, i+1]))}
             for i, p in enumerate(PS)}
res['A_reg'] = float(beta[0])
# ---- P4: Law A vs Law M, fitted on ODD d, predicting EVEN d
S = np.array([Sfun(int(d)) for d in ds]); Mv = np.array([Mfun(int(d)) for d in ds])
odd = (ds % 2 == 1); ev = ~odd
def fitA(mask):
    G = np.column_stack([np.ones(mask.sum()), -S[mask]])
    b, *_ = np.linalg.lstsq(G, r[mask], rcond=None); return b
def fitM(mask):
    g = Mv[mask]; return float(g @ r[mask] / (g @ g))
bA = fitA(odd); AM = fitM(odd)
predA_even = bA[0] - bA[1] * S[ev]; predM_even = AM * Mv[ev]
obs = float(r[ev].mean()); se = float(r[ev].std(ddof=1) / np.sqrt(ev.sum()))
res['P4a'] = {'even_obs': obs, 'even_se': se, 'n_even': int(ev.sum()),
              'predA': float(predA_even.mean()), 'predM': float(predM_even.mean()),
              'zA': float((obs - predA_even.mean())/se), 'zM': float((obs - predM_even.mean())/se),
              'A_odd': float(bA[0]), 'kappa_rel_odd': float(bA[1]/bA[0]) if bA[0] else float('nan'),
              'AM_odd': AM}
# in-sample chi2/dof on all d
allm = np.ones(len(ds), bool)
bA2 = fitA(allm); AM2 = fitM(allm)
rA = r - (bA2[0] - bA2[1]*S); rM = r - AM2*Mv
res['P4b'] = {'chi2dof_A': float(rA @ rA / (len(ds)-2)), 'chi2dof_M': float(rM @ rM / (len(ds)-1)),
              'A_all': float(bA2[0]), 'kappa_rel_all': float(bA2[1]/bA2[0]), 'AM_all': AM2}
# ---- P5: near/far split of the PRIME-EVEN gap
rn = detrend(ds, cnear)
isp = np.array([all(int(d) % q for q in range(2, int(int(d)**0.5)+1)) and d > 1 for d in ds])
gap_full = float(r[isp].mean() - r[ev].mean()); gap_near = float(rn[isp].mean() - rn[ev].mean())
res['P5'] = {'gap_full': gap_full, 'gap_near': gap_near,
             'frac': float(gap_near/gap_full) if gap_full else float('nan'),
             'n_prime': int(isp.sum()), 'mean_nnear_per_d': float(nnear[ds].mean())}
# ---- P6: Legendre symbols
res['P6'] = {}
for p in (3, 5, 7):
    for lab, f in (('(-d|p)', lambda d: legendre(-int(d), p)), ('(d|p)', lambda d: legendre(int(d), p))):
        sym = np.array([f(d) for d in ds]); m = sym != 0
        if m.sum() < 6: continue
        a, b = r[m][sym[m] == 1], r[m][sym[m] == -1]
        if len(a) < 2 or len(b) < 2: continue
        se2 = np.sqrt(a.var(ddof=1)/len(a) + b.var(ddof=1)/len(b))
        res['P6'][f'p{p}{lab}'] = {'z': float((a.mean()-b.mean())/se2) if se2 > 0 else None,
                                   'n+': len(a), 'n-': len(b)}
res['rho_p'] = float(r[isp].mean() / r[~isp].mean()) if r[~isp].mean() else None
res['prime_comp_z'] = zgap(r, isp)[0]
res['quad_check_prime_comp_z'] = zgap(rq, isp)[0]
print(json.dumps(res, indent=1))
json.dump(res, open(f'main_{tag}.json', 'w'), indent=1)
