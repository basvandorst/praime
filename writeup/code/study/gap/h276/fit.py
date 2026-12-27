"""h276: the bulk exponent with a bootstrap error bar, and the N_f l_f product bound."""
import json, math, sys
import numpy as np

CP = 0.692543 * math.log(2)
LAB = ('1e8', '1e9', '1e10', '1e11', '1e12')


def pairs(d, idx_by_lab):
    """(log10 Kb, log10 Bkb) per scale for a given resample"""
    xs, ys = [], []
    for lab in LAB:
        R = d[lab]['rows']; idx = idx_by_lab[lab]
        g = lambda k: np.array([R[i][k] for i in idx], float)
        Bkb = 12 * g('Qb').mean() / (g('Nb').mean() * g('Lb').mean())
        xs.append(math.log10(g('Kb').mean())); ys.append(math.log10(Bkb))
    return np.array(xs), np.array(ys)


def run(fn, nboot=2000, seed=4242):
    d = json.load(open(fn))
    full = {lab: np.arange(len(d[lab]['rows'])) for lab in LAB}
    x0, y0 = pairs(d, full)
    slope0, inter0 = np.polyfit(x0, y0, 1)
    rng = np.random.default_rng(seed)
    sl = []
    for _ in range(nboot):
        idx = {lab: rng.integers(0, len(d[lab]['rows']), len(d[lab]['rows'])) for lab in LAB}
        try:
            x, y = pairs(d, idx)
            sl.append(np.polyfit(x, y, 1)[0])
        except Exception:
            pass
    sl = np.array(sl)
    return dict(fn=fn, slope=float(slope0), se=float(sl.std(ddof=1)),
                lo=float(np.percentile(sl, 2.5)), hi=float(np.percentile(sl, 97.5)),
                kmin=float(10 ** x0.min()), kmax=float(10 ** x0.max()),
                const=[float(10 ** y0[i] * 10 ** (0.5 * x0[i])) for i in range(len(LAB))])


out = {}
for fn in ('w20.json', 'oct.json'):
    r = run(fn); out[fn] = r
    c = np.array(r['const'])
    print('%-9s slope = %+.4f +- %.4f   95%% [%+.4f, %+.4f]   k range %.2f..%.2f'
          % (fn, r['slope'], r['se'], r['lo'], r['hi'], r['kmin'], r['kmax']))
    print('          B*sqrt(k): %s  mean %.4f  spread %.2f %%'
          % (' '.join('%.4f' % v for v in c), c.mean(), 100 * c.std(ddof=1) / c.mean()))
    print('          sigma from -1/2: %+.2f    sigma from -1: %+.2f'
          % ((r['slope'] + 0.5) / r['se'], (r['slope'] + 1) / r['se']))

# pooled over both windows: 10 (k, B) points, one law
d20 = json.load(open('w20.json')); doc = json.load(open('oct.json'))
X, Y = [], []
for d in (d20, doc):
    for lab in LAB:
        X.append(math.log10(d[lab]['Kb']['v'])); Y.append(math.log10(d[lab]['Bkb']['v']))
s, i = np.polyfit(X, Y, 1)
res = np.array(Y) - (s * np.array(X) + i)
print('\npooled over BOTH windows (10 points): slope %+.4f  rms resid %.4f dex (%.1f %%)'
      % (s, res.std(ddof=1), 100 * (10 ** res.std(ddof=1) - 1)))
out['pooled'] = {'slope': float(s), 'rms_resid_dex': float(res.std(ddof=1))}

# --- P7: the product bound N_f l_f >= 2 sum_frag |B| , and the implied one-sided exponents ---
print('\nP7  product bound  N_f*l_f >= 2*sum_frag|B| = 2*share_f*mu   (proved, |B_r| <= l_r/2)')
print('%-6s %10s %10s %8s %10s %10s' % ('Y', 'N_f*l_f', '2*M_f', 'ratio', 'N_f', 'l_f'))
rows = []
for lab in LAB:
    a = d20[lab]
    Yc = a['Yc']; mu = CP * Yc ** (1 / 3)
    prod = a['Nf']['v'] * a['Lf']['v']; bound = 2 * a['share_f']['v'] * mu
    rows.append((Yc, prod, bound, a['Nf']['v'], a['Lf']['v']))
    print('%-6s %10.1f %10.1f %8.3f %10.1f %10.3f'
          % (lab, prod, bound, prod / bound, a['Nf']['v'], a['Lf']['v']))
out['product'] = [{'Yc': r[0], 'prod': r[1], 'bound': r[2]} for r in rows]
lx = np.log10([r[0] for r in rows])
print('  exponent of N_f*l_f      = %+.4f   (2*M_f: %+.4f ; derived cap 1/4+1/6 = %.4f)'
      % (np.polyfit(lx, np.log10([r[1] for r in rows]), 1)[0],
         np.polyfit(lx, np.log10([r[2] for r in rows]), 1)[0], 1/4 + 1/6))
print('  exponent of N_f          = %+.4f   (cap 1/4) ; of l_f = %+.4f  (cap 1/6)'
      % (np.polyfit(lx, np.log10([r[3] for r in rows]), 1)[0],
         np.polyfit(lx, np.log10([r[4] for r in rows]), 1)[0]))
json.dump(out, open('fit.json', 'w'), indent=1)
