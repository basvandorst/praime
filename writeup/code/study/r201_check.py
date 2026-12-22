#!/usr/bin/env python3
"""Independent check of round 201 (writeup/code/study/r201.py), registration round201.txt.

1. Own one-shot numpy sieve to 1.56e8 + 3e3; for the first 1e6 primes >= 1e8 recompute g and M_W
   (W1, W2, W3, W3b, N) with a plain psi (cumulative ln over the primes, loop over prime powers) and
   compare with the raw dump: g exact, |dM| <= 4e-3 (float32 storage of values up to 1e4).
2. The uniform reference E_u[M_W] on [1e8, 1.02e8): direct sum over every integer of the range
   (psi tabulated at every integer) against the prime-power formula with G exact (cumulative 1/ln n):
   agreement to 1e-3.  The pipeline's own formula (with Euler-Maclaurin) is checked per bin against its
   own direct block sums inside r201.py (T_em_bins vs T_direct_bins); here the method is re-derived.
3. Pooled r_W and the natural slopes recomputed from the dump with own binning and float64
   standardisation, against r201.json to 1e-6 (r) and 1e-4 relative (slope).
4. The predictions recomputed from the registered formulas: r_pred per window from the dumped sd's,
   D_pred = -ln 3/2 + e_W, the near-window slope prediction from own S(d) and own C.
Run: (ulimit -v 1500000; timeout 1800 nice .venv/bin/python3 writeup/code/study/r201_check.py)
"""
import os, json, math
import numpy as np
SCRATCH = '/home/bas/.claude/jobs/984f6317/tmp/r201'
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r201.json')))
WIN = {'W1': ((11, 10), (13, 10)), 'W2': ((101, 100), (103, 100)), 'W3': ((1001, 1000), (1003, 1000)),
       'W3b': ((1003, 1000), (1009, 1000)), 'N': ((1, 1), (1001, 1000))}
BASE = ['W1', 'W2', 'W3', 'W3b', 'N']; RATIO3 = ['W1', 'W2', 'W3', 'W3b']
ok = True
def rep(name, cond, *vals):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name, *vals, flush=True)
def pth(n): return os.path.join(SCRATCH, n)

# ---- 1. own sieve, raw values
X0 = 10 ** 8; NCHK = 10 ** 6; TOP = int(1.3 * (X0 + NCHK * 20)) + 3000   # the 1e6 primes span about 1.85e7 integers
s = np.ones(TOP + 1, bool); s[:2] = False
for i in range(2, int(TOP ** 0.5) + 1):
    if s[i]: s[i * i::i] = False
P = np.nonzero(s)[0].astype(np.int64); del s
cum = np.concatenate(([0.0], np.cumsum(np.log(P.astype(np.float64)))))
def theta(y): return cum[np.searchsorted(P, y, side='right')]
def psi(y):
    y = np.asarray(y, dtype=np.int64); out = theta(y); k = 2
    while 2 ** k <= y.max():
        r = np.floor(y ** (1.0 / k)).astype(np.int64)
        r = np.where((r + 1) ** k <= y, r + 1, r); r = np.where(r ** k > y, r - 1, r)
        out += theta(r); k += 1
    return out
i0 = int(np.searchsorted(P, X0)); pc = P[i0:i0 + NCHK]; gc = P[i0 + 1:i0 + NCHK + 1] - pc
assert int(pc[-1] * 1.3) + 10 < TOP
pd = np.fromfile(pth('p.u32'), dtype=np.uint32)          # kept as uint32 (memory); cast per slice
j0 = int(np.searchsorted(pd, X0)); rep('dump prime slice', np.array_equal(pd[j0:j0 + NCHK], pc))
n_dump = len(pd); rep('N = pi(1e9) - pi(1e7)', n_dump == 50847534 - 664579, n_dump)
gd = np.fromfile(pth('g.u16'), dtype=np.uint16, count=NCHK, offset=2 * j0).astype(np.int64)
rep('g exact', np.array_equal(gd, gc), int(gc.max()))
Mc = {}
for w, (a, b) in WIN.items():
    ya = (pc * a[0]) // a[1]; yb = (pc * b[0]) // b[1]
    Mc[w] = psi(yb) - psi(ya) - (yb - ya)
    md = np.fromfile(pth('M_%s.f32' % w), dtype=np.float32, count=NCHK, offset=4 * j0).astype(np.float64)
    rep('M_%s matches dump (max |dM|)' % w, np.max(np.abs(md - Mc[w])) <= 4e-3, float(np.max(np.abs(md - Mc[w]))), 'sd', round(float(Mc[w].std()), 1))

# ---- 2. uniform reference on [1e8, 1.02e8): direct vs prime-power formula
N0, N1 = 10 ** 8, 102_000_000
Y1 = (N1 * 1009) // 1000 + 2          # largest y needed (W3b's upper edge); W1 needs 1.3 N1 -> handled separately below
# psi tabulated at every integer in [N0, Ytop] with Ytop = floor(1.3 N1)
Ytop = (N1 * 13) // 10 + 1
lam = np.zeros(Ytop - N0 + 1)
pr = P[(P >= N0) & (P <= Ytop)]; lam[pr - N0] = np.log(pr.astype(float))
for r in P[P <= int(Ytop ** 0.5) + 1].tolist():
    q = r * r
    while q <= Ytop:
        if q >= N0: lam[q - N0] += math.log(r)
        q *= r
psi_tab = np.cumsum(lam) + float(psi(np.array([N0 - 1]))[0]); del lam     # psi_tab[y - N0] = psi(y)
nn = np.arange(N0, N1, dtype=np.int64); wln = 1.0 / np.log(nn.astype(float)); Tsum = float(wln.sum())
Eu_direct = {}
for w, (a, b) in WIN.items():
    ya = (nn * a[0]) // a[1]; yb = (nn * b[0]) // b[1]
    Mn = psi_tab[yb - N0] - psi_tab[ya - N0] - (yb - ya)
    Eu_direct[w] = float(np.dot(Mn, wln)) / Tsum
del psi_tab
# prime-power formula with exact G: G(m) = sum_{n=max(m,N0)}^{N1-1} 1/ln n
cw = np.concatenate((np.cumsum(wln[::-1])[::-1], [0.0]))      # cw[i] = sum_{n >= N0+i} 1/ln n, cw[len] = 0
def G(m):
    m = np.clip(m, N0, N1); return cw[m - N0]
qs = P[P <= Ytop]; Lq = np.log(qs.astype(float)); pp = []; lq = []
for r in P[P <= int(Ytop ** 0.5) + 1].tolist():
    q = r * r
    while q <= Ytop: pp.append(q); lq.append(math.log(r)); q *= r
qs = np.concatenate((qs, np.array(pp, np.int64))); Lq = np.concatenate((Lq, np.array(lq)))
def U(c): return float(np.dot(Lq, G(-((-qs * c[1]) // c[0]))))
for w, (a, b) in WIN.items():
    ya = (nn * a[0]) // a[1]; yb = (nn * b[0]) // b[1]
    Eu_f = (U(b) - U(a) - float(np.dot((yb - ya).astype(float), wln))) / Tsum
    rep('E_u[%s] direct vs prime-power formula' % w, abs(Eu_f - Eu_direct[w]) < 1e-3, round(Eu_direct[w], 5), round(Eu_f, 5))
del nn, wln, cw, qs, Lq, P, cum
# sum rule D from own slice: prime-sampled mean on [1e8, 1.02e8) minus E_u direct (one short range: noise, not a rule)
sel = (pc >= N0) & (pc < N1)
for w in BASE:
    print('info D_%s on [1e8,1.02e8) from own slice: %.3f (n = %d primes)' % (w, float(Mc[w][sel].mean()) - Eu_direct[w], int(sel.sum())))

# ---- 3. pooled r_W and slopes from the dump, own binning
edges = np.array([10 ** (7 + 0.1 * i) for i in range(21)]); edges[0] = 1e7; edges[-1] = 1e9
idx = np.searchsorted(pd, np.ceil(edges).astype(np.uint32)).tolist(); idx[-1] = n_dump
del Mc, pc, gc, gd
lp_all = None
g_all = np.fromfile(pth('g.u16'), dtype=np.uint16).astype(np.float32)
res = J['results']; bins = J['bins']
for w in BASE + ['W5', 'comb']:
    if w in BASE: M = np.fromfile(pth('M_%s.f32' % w), dtype=np.float32)
    elif w == 'W5': M = np.fromfile(pth('M_W3.f32'), dtype=np.float32) + np.fromfile(pth('M_W3b.f32'), dtype=np.float32)
    else:
        M = np.zeros(n_dump, np.float32)
        for k, (a, b) in enumerate(zip(idx[:-1], idx[1:])):
            for ww in RATIO3:
                M[a:b] += np.float32(bins[k]['comb_weights'][ww]) * np.fromfile(pth('M_%s.f32' % ww), dtype=np.float32, count=b - a, offset=4 * a)
    S = 0.0; Sb = 0.0; Sw = 0.0; rpred = 0.0
    for k, (a, b) in enumerate(zip(idx[:-1], idx[1:])):
        p = pd[a:b].astype(np.float64); xm = float(p.mean()); g = g_all[a:b].astype(np.float64); g2 = g / np.log(p); del p; m = M[a:b].astype(np.float64)
        S += float(np.sum((g2 - g2.mean()) / g2.std() * (m - m.mean()) / m.std()))
        slope = float(np.mean((g - g.mean()) * (m - m.mean()))) / g.var(); Sb += slope * (b - a)
        lx = math.log(xm); beta = math.log(3) / (2 * (lx - 1))
        bp = {'W5': 2 * beta, 'comb': beta * sum(bins[k]['comb_weights'].values()), 'N': bins[k]['slope_pred_N']}.get(w, beta)
        rpred += bp * g.std() / m.std() * (b - a)
        if w == 'W1' and k in (5, 15): rep('bin %d sd M_W1 vs json' % k, abs(m.std() / bins[k]['M_sd_W1'] - 1) < 1e-5)
        del g, g2, m
    r = S / n_dump; rj = res[w]['pooled']['r']
    rep('r_%s pooled recomputed' % w, abs(r - rj) < 1e-6, r, rj)
    rep('r_pred_%s pooled recomputed' % w, abs(rpred / n_dump - res[w]['pooled']['r_pred']) < 1e-7 + 1e-4 * abs(rpred / n_dump), rpred / n_dump, res[w]['pooled']['r_pred'])
    rep('slope_%s (bin-mean) recomputed' % w, abs(Sb / n_dump - res[w]['pooled']['b_nat_binmean']) <= 1e-4 * max(1, abs(Sb / n_dump)) + 1e-6, Sb / n_dump, res[w]['pooled']['b_nat_binmean'])
    del M

# ---- 4. predictions: sum rule, near-window slope from own S(d)
DM = 1_000_001; C2 = 0.6601618158468696
sv = np.zeros(DM); sv[2::2] = 2 * C2; sv[0] = 1.0     # d = 0 term of cumsum(S - 1) must be 0
sp = np.ones(DM, bool); sp[:2] = False
for i in range(2, int(DM ** 0.5) + 1):
    if sp[i]: sp[i * i::i] = False
for q in np.nonzero(sp)[0][1:].tolist(): sv[q::q] *= (q - 1.0) / (q - 2.0)
F0 = np.cumsum(sv - 1)
L = np.arange(10 ** 4, DM); C = float(np.mean(F0[L] + 0.5 * np.log(L)))
rep('C_MS recomputed', abs(C - J['farfield']['C_MS']) < 2e-3, C, J['farfield']['C_MS'])
rep('C_MS = (1 - gamma - ln 2pi)/2 to 1e-3 (Montgomery-Soundararajan constant)', abs(C - 0.5 * (1 - 0.5772156649015329 - math.log(2 * math.pi))) < 1e-3, C)
rep('F0 small values match', np.max(np.abs(F0[:4001] - np.array(J['farfield']['F0_small']))) < 1e-9)
ghist = np.load(pth('ghist.npy')); cumF0 = np.cumsum(F0[:5000])
bp_pool = 0.0
for k, rec in enumerate(bins):
    h = rec['x_mean'] / 1000; lam_ = rec['ln_x']; F0s = lambda t: -0.5 * math.log(t) + C
    gs = np.nonzero(ghist[k])[0]; cnt = ghist[k][gs].astype(float)
    Eg = np.array([lam_ - gg + 2 * F0s(h) - F0[gg] - ((gg - 1) * F0s(h) - cumF0[gg - 1]) / (lam_ - 1) for gg in gs])
    gbar = np.dot(cnt, gs) / cnt.sum(); slope = float(np.dot(cnt * (gs - gbar), Eg) / np.dot(cnt, (gs - gbar) ** 2))
    bp_pool += slope * rec['n']
    if k == 10: rep('near-window predicted slope bin 10', abs(slope - rec['slope_pred_N']) < 1e-6, slope, rec['slope_pred_N'])
rep('near-window predicted slope pooled', abs(bp_pool / n_dump - J['R5']['b_pred']) < 1e-6, bp_pool / n_dump, J['R5']['b_pred'])
for k in (0, 10, 19):
    a, b = idx[k], idx[k + 1]; hh = pd[a:b:97] // 1000
    rep('D_pred_N bin %d from own F0' % k, abs(float(F0[hh].mean()) - J['bins'][k]['D_pred_N']) < 0.02, float(F0[hh].mean()), J['bins'][k]['D_pred_N'])
for w in RATIO3:
    rep('D_pred_%s = -ln3/2 + e_W' % w, abs(J['sumrule'][w]['pooled']['pred'] - (-0.5 * math.log(3) + J['farfield']['edge'][w]['e_W'])) < 1e-12)
print('ALL PASS' if ok else 'SOME FAIL')
