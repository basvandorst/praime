"""Independent check of round 198: (1) psi(x, chi) from a fresh sympy sieve to 1e8 and the identical estimator on the
sub-window u_j <= 2e7, against r198.json; (2) D_chi(delta) recomputed from scratch and against the proof file's table;
(3) zeros of L(s, chi3), L(s, chi4) by PARI, each confirmed with mpmath and counted against Riemann-von Mangoldt, then the
finite-window expectation of V on the same grid (the diagonal + off-diagonal zero double sum) against the measured V.
usage: python3 r198_check.py  (writes r198_check.json)"""
import os, sys, json, math, cmath, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r198

OUT = r198.OUT; GAMMA = 0.5772156649015329
rep = {}
t0 = time.time()
res = json.load(open(os.path.join(OUT, 'r198.json')))

# (1) fresh psi to 1e8, sub-window
LIM = 10 ** 8
flags = np.ones(LIM, dtype=bool); flags[:2] = False                 # plain sieve of Eratosthenes, independent of common.py
for i in range(2, int(LIM ** 0.5) + 1):
    if flags[i]:
        flags[i * i::i] = False
P = np.nonzero(flags)[0].astype(np.int64); del flags
small = [int(p) for p in P[P <= 10 ** 4]]
pw = [(p ** k, p) for p in small for k in range(2, 40) if p ** k < LIM]
nvals = np.concatenate([P, np.array([a for a, _ in pw], dtype=np.int64)])
lam = np.concatenate([np.log(P.astype(np.float64)), np.array([math.log(p) for _, p in pw])])
order = np.argsort(nvals, kind='stable'); nvals = nvals[order]; lam = lam[order]
def psi_at(xs, weight):                       # sum_{n <= x} Lambda(n) weight(n), longdouble cumsum
    cs = np.cumsum(lam.astype(np.longdouble) * weight); k = np.searchsorted(nvals, np.floor(xs).astype(np.int64), side='right')
    return np.where(k > 0, cs[np.maximum(k - 1, 0)], 0)
Nsub = int(math.floor(math.log(2e7 / r198.T0) / r198.LNR)); u = r198.T0 * np.exp(r198.LNR * (np.arange(r198.J) + 1)); ux = u[:Nsub]
rep['subwindow'] = {}
for nm, (q, a, ch) in r198.CHARS.items():
    if nm == 'zeta':
        wt = np.ones(len(nvals), dtype=np.longdouble); psi = lambda xs: psi_at(xs, wt)
    else:
        tab = np.array([complex(ch.get(r, 0)) for r in range(q)]); vals = tab[nvals % q]
        wr, wi = vals.real.astype(np.longdouble), vals.imag.astype(np.longdouble)
        psi = lambda xs: psi_at(xs, wr).astype(np.float64) + 1j * psi_at(xs, wi).astype(np.float64)
    p0 = psi(ux)
    for d in (0.1, 0.5, 1.0, 2.0, 3.0):
        k = int(round(math.log1p(d) / r198.LNR)); dk = math.expm1(k * r198.LNR)
        Dl = psi(u[k:k + Nsub]) - p0 - ((u[k:k + Nsub] - ux) if nm == 'zeta' else 0.0)
        V = float(np.mean(np.abs(Dl) ** 2 / (dk * ux))); ref = res['subwindow']['%s_%s' % (nm, d)]
        rep['subwindow']['%s_%s' % (nm, d)] = {'V_check': V, 'V_r198': ref['V'], 'rel': V / ref['V'] - 1, 'points': Nsub, 'points_r198': ref['points']}
del P, lam, nvals, order, pw, small, wt, wr, wi, vals, tab, psi, p0, Dl
import gc; gc.collect()
print('(1) sub-window: max |rel diff| = %.2e (%d points; r198 used %d); %.0f s' % (max(abs(v['rel']) for v in rep['subwindow'].values()), Nsub,
      res['subwindow']['zeta_0.1']['points'], time.time() - t0), flush=True)

# (2) D_chi from scratch (independent code: prime powers by trial division, Omega as written in fact 2050)
def Dchi2(name, d):
    q, a, ch = r198.CHARS[name]
    pp = []
    for n in range(2, int(1 + d) + 1):
        f = [p for p in range(2, n + 1) if n % p == 0 and all(p % r for r in range(2, p))]
        if len(f) == 1:
            pp.append((n, math.log(f[0])))
    if name == 'zeta':
        return math.log(1 / d) - GAMMA - math.log(2 * math.pi) + 2 * math.log1p(d) + (2 + d) / d * math.log1p(d / 2) - 2 / d * sum(L * ((1 + d) / n - 1) for n, L in pp)
    Om = (2 + d) / d * math.log1p(d / 2) if a == 0 else 2 * (1 + d) / d * math.log1p(d) - (2 + d) / d * math.log1p(d / 2)
    return math.log(q / (2 * math.pi * d)) - GAMMA + Om - 2 / d * sum(L * complex(ch.get(n % q, 0)).real * ((1 + d) / n - 1) for n, L in pp)
table = {('chi4', 0.1): 2.3460172309, ('chi4', 0.5): 0.9814217024, ('chi4', 1): 0.5273950277, ('chi4', 2.5): 0.2494544590, ('chi4', 3.5): 0.3102969029,
         ('chi3', 0.1): 2.0583351585, ('chi3', 1): 0.2397129553, ('chi3', 3.5): 0.1543202212, ('chi5', 1): 0.4107405054, ('chi5c', 1): 0.7505385790,
         ('chi5c', 2.5): 0.3261163718, ('chi7c3', 1): 0.7472127421, ('chi7c3', 3.5): 0.2969654583, ('zeta', 0.1): 1.102706, ('zeta', 1): 0.187597, ('zeta', 2): 0.128705}
rep['D_table'] = {'%s_%s' % k: Dchi2(*k) - v for k, v in table.items()}
rep['D_vs_r198'] = max(abs(Dchi2(nm, r['delta_k']) - r['D']) for nm in r198.CHARS for r in res['objects'][nm])
print('(2) D_chi: max |scratch - proof table| = %.1e, max |scratch - r198| = %.1e' % (max(abs(v) for v in rep['D_table'].values()), rep['D_vs_r198']))

# (3) zeros of all seven L-functions by PARI (confirmed with mpmath at sampled zeros, counted against Riemann-von Mangoldt
#     block by block) and zeta's from the repo file; finite-window expectation on the grid of V, of the cross terms and of Q.
import cypari2, mpmath as mp
pari = cypari2.Pari(); pari.allocatemem(100 * 10 ** 6, silent=True); pari.set_real_precision(25)
mp.mp.dps = 20; TMAX = 1000
LDEF = {'chi3': 'lfuncreate(-3)', 'chi4': 'lfuncreate(-4)', 'chi5': 'lfuncreate(5)', 'chi7': 'lfuncreate(-7)',
        'chi5c': ('lfuncreate([znstar(5,1),[1]])', 'lfuncreate([znstar(5,1),[3]])'),
        'chi7c3': ('lfuncreate([znstar(7,1),[2]])', 'lfuncreate([znstar(7,1),[4]])'),
        'chi7c6': ('lfuncreate([znstar(7,1),[1]])', 'lfuncreate([znstar(7,1),[5]])')}
def theta(t, q, a):
    return t / 2 * math.log(q / math.pi) + float(mp.im(mp.loggamma((0.5 + a + 1j * t) / 2)))
ZC = os.path.join(r198.SCR, 'r198_zeros_cache.npz'); zcache = dict(np.load(ZC)) if os.path.exists(ZC) else {}
def pari_zeros(cmd):
    if cmd not in zcache:
        Li = pari.lfuninit(pari(cmd), [TMAX + 5])
        zcache[cmd] = np.array(sorted(set(float(z) for b in range(0, TMAX, 100) for z in pari.lfunzeros(Li, [b, b + 100], 16))))
        np.savez(ZC, **zcache)
    return zcache[cmd]
zeros = {}; rep['zeros'] = {}
zeros['zeta'] = np.loadtxt(os.path.join(OUT, '..', 'riemann', 'zeros_40000_flint.txt')); zeros['zeta'] = zeros['zeta'][zeros['zeta'] <= TMAX]
zeros['zeta'] = np.concatenate([-zeros['zeta'][::-1], zeros['zeta']])
for nm in ('chi3', 'chi4', 'chi5', 'chi7', 'chi5c', 'chi7c3', 'chi7c6'):
    q, a, ch = r198.CHARS[nm]; tab = [complex(ch.get(r, 0)) for r in range(q)]
    if isinstance(LDEF[nm], str):
        zp = pari_zeros(LDEF[nm]); zn = -zp[::-1]; argL = 0.0
    else:
        zp = pari_zeros(LDEF[nm][0]); zn = -pari_zeros(LDEF[nm][1])[::-1]
        argL = float(mp.arg(mp.dirichlet(0.5, tab)))
    # the PARI table for the complex characters: check chi(2) and chi(3) against ours via L-values? simpler: compare the
    # Dirichlet series value at s = 2 of PARI's L with mpmath's for our table
    Lp = pari(LDEF[nm] if isinstance(LDEF[nm], str) else LDEF[nm][0]); v_pari = complex(pari.lfun(Lp, 2)); v_mp = complex(mp.dirichlet(2, tab))
    S = np.arange(1, len(zp) + 1) - np.array([theta(g, q, a) for g in zp]) / math.pi + argL / math.pi
    blocks = [float(S[(zp > b) & (zp <= b + 100)].mean()) for b in range(0, TMAX, 100)]
    resid = max(abs(complex(mp.dirichlet(0.5 + 1j * g, tab))) for g in np.concatenate([zp[::max(1, len(zp) // 40)], zn[::max(1, len(zn) // 40)]]))
    zeros[nm] = np.concatenate([zn, zp])
    rep['zeros'][nm] = {'n_pos': int(len(zp)), 'n_neg': int(len(zn)), 'first_pos': zp[:3].tolist(), 'first_neg': zn[-3:].tolist(), 'S_block_means': blocks,
                        'L2_pari_vs_mpmath': abs(v_pari - v_mp), 'max_abs_L_at_sampled_zeros': float(resid), 'min_gap': float(np.diff(zeros[nm]).min())}
    print('(3) %s: %d + %d zeros to %d (first %.4f / %.4f), block means of S %.2f..%.2f, |L(2)| pari-mpmath %.1e, max|L| at sampled zeros %.1e' % (
        nm, len(zp), len(zn), TMAX, zp[0], zn[-1], min(blocks), max(blocks), abs(v_pari - v_mp), resid), flush=True)
rep['zeros']['zeta'] = {'n': int(len(zeros['zeta']) // 2), 'source': 'writeup/data/riemann/zeros_40000_flint.txt'}
# A_chi(u_j; delta) = sum_rho c_rho u_j^{i gamma}, c_rho = ((1+delta)^rho - 1)/rho, for the five deltas, exps computed once per zero chunk
FIVE = (0.1, 0.5, 1.0, 2.0, 3.0); Nfull = res['N']; lnu = np.log(u[:Nfull]); dks = []
for d in FIVE:
    k = int(round(math.log1p(d) / r198.LNR)); dks.append(math.expm1(k * r198.LNR))
A = {}
for nm, zs in zeros.items():
    rho = 0.5 + 1j * zs; cm = np.stack([((1 + dk) ** rho - 1) / rho for dk in dks], axis=1)       # (nzeros, 5)
    acc = np.zeros((Nfull, 5), dtype=complex)
    for i in range(0, len(zs), 8):
        acc += np.exp(1j * np.outer(lnu, zs[i:i + 8])) @ cm[i:i + 8]
    A[nm] = acc.astype(np.complex64); del acc
names = list(r198.CHARS); rep['window'] = {'V': {}, 'cross': [], 'Q': []}
meas = {nm: {r['delta']: r for r in res['objects'][nm]} for nm in names}
for nm in names:
    rows = []
    for t, d in enumerate(FIVE):
        dk = dks[t]; Ew = float(np.mean(np.abs(A[nm][:, t]) ** 2) / dk); diag = float(np.sum(np.abs(((1 + dk) ** (0.5 + 1j * zeros[nm]) - 1) / (0.5 + 1j * zeros[nm])) ** 2) / dk)
        q = r198.CHARS[nm][0]; trunc = 2 * math.log(max(q, 1) * TMAX / (2 * math.pi)) / (math.pi * TMAX * dk); m = meas[nm][d]
        rows.append({'delta': d, 'E_window': Ew, 'diag_T': diag, 'D': m['D'], 'V': m['V'], 'trunc_bound': trunc, 'V_minus_E': m['V'] - Ew,
                     'pass': abs(m['V'] - Ew) <= 0.01 * m['D'] + trunc})
    rep['window']['V'][nm] = rows
    print('(3) %s: ' % nm + '; '.join('d=%.1f V %.4f E_win %.4f D %.4f (diag_T %.4f) %s' % (r['delta'], r['V'], r['E_window'], r['D'], r['diag_T'], 'ok' if r['pass'] else 'FAIL') for r in rows), flush=True)
cm_meas = {(c['a'], c['b'], c['delta']): c for c in res['cross']}
for i in range(len(names)):
    for j in range(i + 1, len(names)):
        a, b = names[i], names[j]
        for t, d in enumerate(FIVE):
            dk = dks[t]; Cw = complex(np.mean(A[a][:, t] * np.conj(A[b][:, t])) / dk)
            cw = Cw / math.sqrt(meas[a][d]['V'] * meas[b][d]['V']); cmes = complex(cm_meas[(a, b, d)]['re'], cm_meas[(a, b, d)]['im'])
            rep['window']['cross'].append({'a': a, 'b': b, 'delta': d, 'c_window_re': cw.real, 'c_window_im': cw.imag, 'c_meas_re': cmes.real, 'c_meas_im': cmes.imag,
                                           'abs_diff': abs(cw - cmes), 'abs_meas': abs(cmes), 'abs_window': abs(cw)})
qm = {(x['name'], x['delta']): x for x in res['Q']}
for nm in r198.COMPLEX:
    for t, d in enumerate(FIVE):
        Qw = complex(np.mean(A[nm][:, t] ** 2) / dks[t]) / meas[nm][d]['V']; qmes = complex(qm[(nm, d)]['ratio_re'], qm[(nm, d)]['ratio_im'])
        rep['window']['Q'].append({'name': nm, 'delta': d, 'Q_window_re': Qw.real, 'Q_window_im': Qw.imag, 'Q_meas_re': qmes.real, 'Q_meas_im': qmes.imag, 'abs_diff': abs(Qw - qmes)})
cr = rep['window']['cross']
print('(3) cross terms: max |c_meas| %.3f, max |c_window| %.3f, max |c_meas - c_window| %.4f; Q: max |diff| %.4f' % (
    max(x['abs_meas'] for x in cr), max(x['abs_window'] for x in cr), max(x['abs_diff'] for x in cr), max(x['abs_diff'] for x in rep['window']['Q'])))
json.dump(rep, open(os.path.join(OUT, 'r198_check.json'), 'w'), indent=1)
print('done %.0f s' % (time.time() - t0))
