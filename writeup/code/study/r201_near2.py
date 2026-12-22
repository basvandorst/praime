#!/usr/bin/env python3
"""Round 201, post hoc (not registered): the near-window slope E[M_N | g] at second order.

First order (registered): the far fields of the two primes and of the g - 1 composites add, with the pair
sums F0 and the average odds 1/(ln p - 1).  Second order, computed here on the exact singular series:
  (a) the field of the PAIR {p, p+g} on (p+g, p+h] from the exact triple series S3(0, g, n)/S2(g) - 1
      (instead of (S2(n) - 1) + (S2(n-g) - 1)), exact for n <= NEX = 1e5, additive tail beyond;
  (b) the exact conditional odds of each composite p + j in the gap, pi_j = S3(0, j, g)/(S2(g) ln p),
      instead of the average 1/(ln p - 1).
Output: the predicted regression slope per bin (over the g histogram of the data) for the four variants
first / (a) / (b) / (a)+(b), and the measured detrended slope from r201.json; -> r201_near2.json.
Run: (ulimit -v 1500000; timeout 900 nice .venv/bin/python3 writeup/code/study/r201_near2.py)
"""
import os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = '/home/bas/.claude/jobs/984f6317/tmp/r201'
J = json.load(open(os.path.join(HERE, '..', '..', 'data', 'study', 'r201.json')))
NEX = 100_000; C2 = 0.6601618158468696; t0 = time.time()
def base_primes(n):
    s = np.ones(n + 1, bool); s[:2] = False
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]
PR = base_primes(NEX + 400)
S2 = np.zeros(NEX + 401); S2[2::2] = 2 * C2; S2[0] = 1.0
for q in PR[1:].tolist(): S2[q::q] *= (q - 1.0) / (q - 2.0)
F0 = np.cumsum(S2 - 1.0)
C3 = float(np.prod((1 - 3.0 / PR[2:]) / (1 - 1.0 / PR[2:]) ** 3))        # q >= 5, tail beyond 1e5 negligible (1e-10)
Cms = J['farfield']['C_MS']; F0s = lambda L: -0.5 * math.log(L) + Cms
def S3_row(g, nmax):
    """S3(0, g, n) for n = 0..nmax (n != 0, g), exact Euler product."""
    n = np.arange(nmax + 1); out = np.full(nmax + 1, 4.0 * C3)          # q = 2: all even -> f_2(1) = 4
    out[n % 2 == 1] = 0.0
    r3 = np.stack([np.zeros(nmax + 1), np.full(nmax + 1, g % 3), n % 3]); nu3 = np.array([len(set(c)) for c in r3.T.tolist()])
    out *= np.where(nu3 == 1, 9 / 4, np.where(nu3 == 2, 9 / 8, 0.0))
    for q in PR[2:].tolist():
        if q > nmax and q > g: break
        one = (1 - 2.0 / q) / (1 - 3.0 / q); all3 = (1 - 1.0 / q) / (1 - 3.0 / q)
        if g % q == 0:
            out *= one; out[0::q] *= all3 / one
        else:
            out[0::q] *= one; out[g % q::q] *= one
    return out
bins = J['bins']; ghist = np.load(os.path.join(SCRATCH, 'ghist.npy')); res = {'bins': [], 'C3': C3}
cumF0 = np.cumsum(F0)
for k, rec in enumerate(bins):
    h = int(round(rec['x_mean'] / 1000)); lam = rec['ln_x']; gs = np.nonzero(ghist[k])[0]; cnt = ghist[k][gs].astype(float)
    hx = min(h, NEX)
    pred = {v: [] for v in ('first', 'a', 'b', 'ab')}
    for g in gs.tolist():
        row = S3_row(g, max(hx, g) + 1) / S2[g]
        # pair field on (g, h]: first order vs exact triple to hx, additive tail hx..h
        pair_first = (F0s(h) - F0[g]) + F0s(h - g)
        tail = ((F0s(h) - F0s(hx)) + (F0s(h - g) - F0s(hx - g))) if h > hx else 0.0
        pair_exact = float(np.sum(row[g + 1:hx + 1] - 1.0)) + tail
        # composites j = 1..g-1: field (F0s(h - j) - F0(g - j)) ~ F0s(h) - F0(g - j); odds average vs exact
        fld = np.array([F0s(h) - F0[g - j] for j in range(1, g)])
        odds_avg = np.full(g - 1, 1.0 / (lam - 1))
        pj = row[1:g] / lam; odds_ex = pj / (1 - pj)
        base = lam - g
        pred['first'].append(base + pair_first - float(np.dot(odds_avg, fld)))
        pred['a'].append(base + pair_exact - float(np.dot(odds_avg, fld)))
        pred['b'].append(base + pair_first - float(np.dot(odds_ex, fld)))
        pred['ab'].append(base + pair_exact - float(np.dot(odds_ex, fld)))
    gbar = np.dot(cnt, gs) / cnt.sum(); den = np.dot(cnt, (gs - gbar) ** 2)
    out = {'bin': k, 'h': h, 'n': rec['n'], 'measured_b_detr': rec['slope_detr']['N'], 'registered_pred': rec['slope_pred_N']}
    for v, E in pred.items():
        E = np.array(E); out['slope_' + v] = float(np.dot(cnt * (gs - gbar), E) / den)
        out['mean_' + v] = float(np.dot(cnt, E) / cnt.sum())
    res['bins'].append(out); print(k, {a: round(b, 4) for a, b in out.items() if a.startswith(('slope', 'meas', 'reg'))}, round(time.time() - t0), flush=True)
wn = np.array([b['n'] for b in res['bins']], float); wn /= wn.sum()
res['pooled'] = {v: float(np.dot(wn, [b[v] for b in res['bins']])) for v in ('measured_b_detr', 'registered_pred', 'slope_first', 'slope_a', 'slope_b', 'slope_ab')}
res['pooled']['se_measured'] = J['R5']['se']; res['seconds'] = round(time.time() - t0, 1)
json.dump(res, open(os.path.join(HERE, '..', '..', 'data', 'study', 'r201_near2.json'), 'w'), indent=1)
print(json.dumps(res['pooled'], indent=1))
