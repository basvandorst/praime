#!/usr/bin/env python3
"""Independent check of round 199 (writeup/code/study/r199.py).

1. Own one-shot numpy sieve to 1.33e8 + 3000; for the first 10^6 primes >= 1e8 recompute g, N_H and
   M(p) = psi(13p//10) - psi(11p//10) - 0.2 p (psi with prime powers, via a plain loop over k)
   and compare with the raw dump of r199.py: exact equality for g, N_H; |dM| < 1e-4 (rounding of the summed logs).
2. Prime counts of the dump against the known pi(1e7) = 664,579 and pi(1e9) = 50,847,534.
3. Pooled and per-decade r_A..r_D recomputed from the raw dump with its own binning and standardisation,
   compared with r199.json to 1e-6; also the two-layer predictions r_A, r_C recomputed from the
   registered formulas with the dumped sd's.
Run: (ulimit -v 800000; timeout 600 nice .venv/bin/python3 writeup/code/study/r199_check.py)
"""
import os, json, math, sys
import numpy as np
SCRATCH = '/home/bas/.claude/jobs/984f6317/tmp/r199'
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, 'r199.json')))
H = 2000; ok = True
def rep(name, cond, *vals):
    global ok; ok &= bool(cond); print(('PASS ' if cond else 'FAIL ') + name, *vals)

# --- 1. own sieve and raw values
X0 = 10 ** 8; NCHK = 10 ** 6; TOP = int(1.3 * (X0 + 3 * NCHK * 20)) + 3000
s = np.ones(TOP + 1, bool); s[:2] = False
for i in range(2, int(TOP ** 0.5) + 1):
    if s[i]: s[i * i::i] = False
P = np.nonzero(s)[0].astype(np.int64); del s
lnP = np.log(P.astype(np.float64)); cum = np.concatenate(([0.0], np.cumsum(lnP)))
def theta(y): return cum[np.searchsorted(P, y, side='right')]
def psi(y):
    y = np.asarray(y, dtype=np.int64); out = theta(y)
    for k in range(2, 31):
        r = np.array([int(round(v ** (1.0 / k))) for v in y.tolist()], dtype=np.int64)
        r = np.where((r + 1) ** k <= y, r + 1, r); r = np.where(r ** k > y, r - 1, r)
        if (r >= 2).any(): out = out + theta(r)
    return out
i0 = int(np.searchsorted(P, X0)); p = P[i0:i0 + NCHK]
assert int(p[-1] * 1.3) + 10 < TOP
g = P[i0 + 1:i0 + NCHK + 1] - p
nh = np.searchsorted(P, p + H, side='right') - np.arange(i0 + 1, i0 + NCHK + 1)
m = psi(13 * p // 10) - psi(11 * p // 10) - 0.2 * p
pd = np.fromfile(os.path.join(SCRATCH, 'p.u32'), dtype=np.uint32)
j0 = int(np.searchsorted(pd, np.uint32(X0))); n = len(pd)
rd = lambda name, dt: np.fromfile(os.path.join(SCRATCH, name), dtype=dt, count=NCHK, offset=j0 * np.dtype(dt).itemsize)
rep('primes agree', np.array_equal(pd[j0:j0 + NCHK].astype(np.int64), p))
rep('gaps agree', np.array_equal(rd('g.u16', np.uint16).astype(np.int64), g))
rep('N_H agree', np.array_equal(rd('nh.u16', np.uint16).astype(np.int64), nh))
dm = np.abs(rd('m.f64', np.float64) - m).max(); rep('M agree (1e-4: rounding of 6e7 summed logs)', dm < 1e-4, dm)
# --- 2. counts
rep('n = pi(1e9) - pi(1e7)', n == 50847534 - 664579, n)
rep('first/last prime', pd[0] == 10000019 and pd[-1] == 999999937, int(pd[0]), int(pd[-1]))
# --- 3. correlations from the raw dump
edges = np.array([10 ** (7 + 0.1 * i) for i in range(21)]); edges[0] = 10 ** 7; edges[-1] = 10 ** 9
idx = np.searchsorted(pd, edges.astype(np.uint32)).tolist(); idx[-1] = n; del pd
del P, lnP, cum, p, g, nh, m
def sl(name, dt, a, b): return np.fromfile(os.path.join(SCRATCH, name), dtype=dt, count=b - a, offset=a * np.dtype(dt).itemsize)
def std(a): a = np.asarray(a, dtype=np.float64); return (a - a.mean()) / a.std()
acc = {k: [0.0, 0.0] for k in 'ABCD'}            # [first decade, second decade] sums of L~ M~
for bi, (a, b) in enumerate(zip(idx[:-1], idx[1:])):
    mt = std(sl('m.f64', np.float64, a, b)); g = sl('g.u16', np.uint16, a, b).astype(np.float64); nh = sl('nh.u16', np.uint16, a, b).astype(np.float64)
    for k, L in (('A', g), ('B', g % 6 == 0), ('C', nh), ('D', 1 - 2 * (nh % 2))):
        acc[k][bi // 10] += float(np.dot(std(L), mt))
dec = {'1e7-1e8': (0, idx[10]), '1e8-1e9': (idx[10], n), 'pooled': (0, n)}
for key in 'ABCD':
    for name, (a, b) in dec.items():
        tot = acc[key][0] if name == '1e7-1e8' else acc[key][1] if name == '1e8-1e9' else sum(acc[key])
        r = tot / (b - a); r0 = J['results'][key][name]['r']
        rep('r_%s %s' % (key, name), abs(r - r0) < 1e-6, round(r, 7), round(r0, 7), 'z', round(J['results'][key][name]['z'], 2))
# two-layer predictions from the registered formulas and the dumped sd's
for name in ('1e7-1e8', '1e8-1e9'):
    D = J['decades'][name]; lx = math.log(D['x_mean'])
    rA = math.log(3) / (2 * (lx - 1)) * D['g_sd'] / D['m_sd']; rC = -math.log(3) / 2 * (1 + 1 / lx) * D['nh_sd'] / D['m_sd']
    rep('pred r_A %s' % name, abs(rA - D['r_A_pred']) < 1e-9, '%.2e' % rA)
    rep('pred r_C %s' % name, abs(rC - D['r_C_pred']) < 1e-9, '%.2e' % rC)
    rep('|pred| < 1 SE %s' % name, abs(rA) < J['results']['A'][name]['se_shift'] and abs(rC) < J['results']['C'][name]['se_shift'])
# pass rule
for key in 'ABCD':
    rep('pass rule %s' % key, abs(J['results'][key]['pooled']['z']) < 3 and all(abs(J['results'][key][d]['z']) < 3.5 for d in ('1e7-1e8', '1e8-1e9')),
        [round(J['results'][key][d]['z'], 2) for d in ('1e7-1e8', '1e8-1e9', 'pooled')])
print('ALL PASS' if ok else 'SOME FAIL')
