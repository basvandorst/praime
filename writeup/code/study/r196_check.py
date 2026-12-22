#!/usr/bin/env python3
"""Round 196, independent check (reads r196.json and r196_win2e7.json, recomputes everything else).
1. Primes from sympy.primerange to 1e8 (not our sieve); psi on the same ln-grid; the identical estimator
   in the window [1e3, 2e7]; compared with r196.py run with R196_WINDOW=1e3,2e7 (same data, other code path).
2. D(delta) from scratch (mpmath, Lambda via sympy.factorint) against the D column of r196.json.
3. D(delta) from the 40,000 zeros (diagonal sum + smooth tail) against the closed form.
4. The pre-registered rules R1, R2, R3 and the control, evaluated on r196.json; a table for the note.
Run: (ulimit -v 1500000; timeout 1500 nice .venv/bin/python3 writeup/code/study/r196_check.py)
"""
import os, json, math, time
import numpy as np, mpmath as mp, sympy
HERE = os.path.dirname(os.path.abspath(__file__)); t0 = time.time(); FAIL = []
def chk(name, ok, msg=''):
    if not ok: FAIL.append(name)
    print(('ok    ' if ok else 'FAIL  ') + name + ('   ' + msg if msg else ''), flush=True)
res = json.load(open(os.path.join(HERE, 'r196.json'))); res2 = json.load(open(os.path.join(HERE, 'r196_win2e7.json')))
coarse = [r for r in res['rows'] if r['grid'] == 'coarse']

# ---- 1. primes from sympy, estimator in [1e3, 2e7]
XT = 10 ** 8; P = np.fromiter(sympy.primerange(2, XT + 1), dtype=np.int64)
chk('pi(1e8) = 5761455 (sympy)', len(P) == 5761455, str(len(P)))
pp = sorted((p ** k, math.log(p)) for p in P[P <= 10 ** 4].tolist() for k in range(2, 30) if p ** k <= XT)
pn = np.array([a for a, b in pp], float); pc = np.concatenate(([0.0], np.cumsum([b for a, b in pp])))
cl = np.concatenate(([0.0], np.cumsum(np.log(P.astype(float)))))
h = 1e-5; y0 = math.log(10.0); n = int(math.floor((math.log(XT) - y0) / h)) + 1
ys = y0 + h * np.arange(n); xs = np.exp(ys)
psi = cl[np.searchsorted(P, xs, side='right')] + pc[np.searchsorted(pn, xs, side='right')]
chk('psi(1e8) - 1e8 = -1757.2034 (echo note)', abs((cl[-1] + pc[np.searchsorted(pn, XT, side='right')]) - XT + 1757.2034) < 5e-4)
W0, W1 = math.log(1e3), math.log(2e7); L = W1 - W0
w = np.where((ys >= W0) & (ys <= W1), 1 - np.cos(2 * math.pi * (ys - W0) / L), 0.0); w /= w.sum()
rows2 = {r['delta_nom']: r for r in res2['rows']}
for d in (0.1, 0.5, 1.0, 1.5, 2.0, 3.0):
    k = int(round(math.log1p(d) / h)); dk = math.expm1(k * h)
    Delta = psi[k:] - psi[:n - k] - dk * xs[:n - k]
    A = float(np.dot(w[:n - k], Delta ** 2 / (dk * xs[:n - k])))
    chk('window [1e3, 2e7], delta %.1f: sympy primes A = %.6f vs r196.py %.6f' % (d, A, rows2[d]['A']), abs(A - rows2[d]['A']) < 1e-6)
print('[%.0f s]' % (time.time() - t0))

# ---- 2. D from scratch
mp.mp.dps = 30
def Lam(m):
    f = sympy.factorint(m); return mp.log(list(f)[0]) if len(f) == 1 else mp.mpf(0)
def D_mp(d, corner=True):
    d = mp.mpf(d); v = -mp.log(d) - mp.euler - mp.log(2 * mp.pi) + 2 * mp.log(1 + d) + (2 + d) / d * mp.log(1 + d / 2)
    if corner: v -= 2 / d * sum(Lam(m) * ((1 + d) / m - 1) for m in range(2, int(mp.floor(1 + d)) + 1))
    return v
md = max(abs(float(D_mp(r['delta'])) - r['D']) for r in res['rows']); chk('D(delta) closed form, all rows, max |mpmath - r196| = %.1e' % md, md < 1e-12)
mn = max(abs(float(D_mp(r['delta'], False)) - r['D_nocorner']) for r in res['rows']); chk('D without corner, max diff = %.1e' % mn, mn < 1e-12)
for d, ref in ((0.1, 1.102706), (1.0, 0.187597), (2.0, 0.128705)):
    chk('D(%g) = %.6f (fact 2050)' % (d, ref), abs(float(D_mp(d)) - ref) < 1e-6, '%.7f' % float(D_mp(d)))
chk('D(1) = ln(27/4pi) - gamma', abs(float(D_mp(1) - (mp.log(27 / (4 * mp.pi)) - mp.euler))) < 1e-25)
for d, j in ((1, -math.log(2)), (2, -2 * math.log(3) / 6), (3, -2 * math.log(2) / 12), (4, -2 * math.log(5) / 20)):
    e = 1e-6; num = float((D_mp(d + e) - D_mp(d)) / e - (D_mp(d) - D_mp(d - e)) / e)
    chk('slope jump of D at delta = %d: %.5f vs -2 Lambda(n)/(n(n-1)) = %.5f' % (d, num, j), abs(num - j) < 1e-4)
S = lambda d: math.log(1 / d) + 1 - 0.5772156649015329 - math.log(2 * math.pi)
ms = max(abs(S(r['delta']) - r['S']) for r in res['rows']); chk('S(delta) sieve law, max diff = %.1e' % ms, ms < 1e-12)

# ---- 3. D from the zeros
g = np.loadtxt(os.path.join(HERE, '..', '..', 'data', 'riemann', 'zeros_40000_flint.txt')); g = g if g.ndim == 1 else g[:, -1]
T = g[-1]; chk('40,000 zeros, T = %.3f' % T, len(g) == 40000 and abs(T - 33190.012) < 0.01)
for d in (0.1, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5):
    s, u = math.sqrt(1 + d), math.log1p(d)
    hd = ((s - 1) ** 2 + 4 * s * np.sin(u * g / 2) ** 2) / (0.25 + g ** 2)
    tail = (2 + d) / (2 * math.pi) * (math.log(T / (2 * math.pi)) + 1) / T          # mean of sin^2 = 1/2: h ~ (2+d)/t^2
    Dz = (2 / d) * (hd.sum() + tail); dd = Dz - float(D_mp(d))
    tol = 1e-4 if d not in (1.0, 2.0, 3.0) else 3e-5 + 2 * (math.log(2) if d in (1.0, 3.0) else math.log(3)) / (math.pi * d * T)
    chk('D(%.1f) from zeros %.6f vs closed %.6f (diff %+.1e)' % (d, Dz, float(D_mp(d)), dd), abs(dd) < tol)

# ---- 4. the rules
tolR1 = lambda r: 0.012 + 0.015 * r['D']
worst = max(res['rows'], key=lambda r: abs(r['A'] - r['D']) / tolR1(r))
chk('R1: |A - D| <= 0.012 + 0.015 D on all %d rows; worst delta %.3f: |A-D| = %.5f (tol %.4f)' %
    (len(res['rows']), worst['delta'], abs(worst['A'] - worst['D']), tolR1(worst)), all(abs(r['A'] - r['D']) <= tolR1(r) for r in res['rows']))
r2 = max(abs(r['A'] - r['D'] - r['W']) for r in coarse); chk('R2: max |A - D - W| over coarse grid = %.1e <= 2e-3' % r2, r2 <= 2e-3)
for c in res['corners']:
    d0 = c['delta0']; dev = c['SD_A'] - c['SD_D']; seen = c['SD_A'] - c['SD_D_nocorner']
    if d0 in (1.0, 2.0): ok = abs(dev) <= 0.01 and abs(seen) > 0.02
    elif d0 in (3.0, 4.0): ok = abs(dev) <= 0.01 and seen < 0
    else: ok = abs(dev) <= 0.01
    chk('R3 corner delta0 = %.1f: SD_A %+.5f  SD_D %+.5f  SD_D,nocorner %+.5f  (dev %+.1e, seen %+.4f; fit jumps A %+.4f D %+.4f, pred %+.4f)' %
        (d0, c['SD_A'], c['SD_D'], c['SD_D_nocorner'], dev, seen, c['jump_fit_A'], c['jump_fit_D'], c['jump_pred']), ok)
for d in (0.1, 0.5, 1.0):
    r = next(r for r in coarse if r['delta_nom'] == d); gap = abs(r['A'] - r['S'])
    chk('control delta %.1f: |A - S| = %.4f > 3 SE = %.4f and > 5 tol = %.4f' % (d, gap, 3 * r['SE_oct'], 5 * tolR1(r)), gap > 3 * r['SE_oct'] and gap > 5 * tolR1(r))
# other reported numbers
print('max |A_h2 - A| (grid error) = %.1e' % max(abs(r['A_h2'] - r['A']) for r in coarse))
print('max |A_double - A| = %.1e;  max |A_double - D| = %.1e' % (max(abs(r['A_double'] - r['A']) for r in coarse), max(abs(r['A_double'] - r['D']) for r in coarse)))
print('max |A - D| coarse = %.1e, fine = %.1e; mean (A - D) coarse = %+.1e' % (max(abs(r['A'] - r['D']) for r in coarse),
      max(abs(r['A'] - r['D']) for r in res['rows'] if r['grid'] == 'fine'), np.mean([r['A'] - r['D'] for r in coarse])))
print('max |W - W_band30| = %.1e, max |W - W_T1000| = %.1e' % (max(abs(r['W'] - r['W_band30']) for r in coarse), max(abs(r['W'] - r['W_T1000']) for r in coarse)))
print('\n| delta | A (primes) | SE (octaves) | D | A - D | W (zeros) | A - D - W | S (sieve) | A - S |')
print('|---|---|---|---|---|---|---|---|---|')
for d in (0.05, 0.1, 0.2, 0.3, 0.5, 0.74, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
    r = min(coarse, key=lambda r: abs(r['delta_nom'] - d))
    print('| %.2f | %.5f | %.4f | %.5f | %+.5f | %+.5f | %+.5f | %+.4f | %+.4f |' % (r['delta'], r['A'], r['SE_oct'], r['D'], r['A'] - r['D'], r['W'], r['A'] - r['D'] - r['W'], r['S'], r['A'] - r['S']))
print('\nR range in the window at delta 0.1, 0.5, 1: ' + ', '.join('%.3f-%.3f' % (r['R_min_window'], r['R_max_window']) for r in coarse if r['delta_nom'] in (0.1, 0.5, 1.0)))
print('octaves at delta 0.1:', ' '.join('%.3f' % v for v in next(r for r in coarse if r['delta_nom'] == 0.1)['octaves']))
print('\n%d failed: %s  [%.0f s]' % (len(FAIL), FAIL, time.time() - t0))
