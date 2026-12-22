#!/usr/bin/env python3
"""Round 206, post hoc (after the registered run): why theta -> -theta is not a symmetry.
Reads the cached grid of r206.py (<scratch>/grid_8000_0.025.npz) and r206.json; writes r206_sign.json.
 1. E[Z1 Z2] against 2 cos(2 alpha) L(1, (./5)) (the diagonal of the cross term), alpha = arg omega.
 2. At each extremum of the completed function of L(chi) between two zeros: value v, Z2 there;
    first-order critical defect eps_c = |v/Z2|; the sign s = sign(v Z2) decides which sign of theta kills the pair
    (v Z2 < 0: +theta; v Z2 > 0: -theta). First-order prediction of N_off(+-eps) = #{eps_c < eps, sign}.
 3. Slopes of ln N_off against ln eps per sign, and for the control C1.
Usage: r206_sign.py <scratch>"""
import sys, os, json, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r206
scratch = sys.argv[1]
here = os.path.dirname(os.path.abspath(__file__))
R = json.load(open(os.path.join(here, '..', '..', 'data', 'study', 'r206.json')))
T, h = int(R['T_max']), R['step']
t, z1, z2, _ = r206.grid(scratch, T, h)
g = r206.gfun(t)
d1 = r206.deriv(z1, h) + g*z1
out = {}
alpha = math.atan(r206.KAPPA)
L1 = 2*math.log((1 + math.sqrt(5))/2)/math.sqrt(5)
out['mean_Z1Z2'] = float(np.mean(z1*z2)); out['pred_Z1Z2'] = 2*math.cos(2*alpha)*L1
out['mean_Z1sq'] = float(np.mean(z1*z1)); out['mean_Z2sq'] = float(np.mean(z2*z2))
dd1 = r206.deriv(r206.deriv(z1, h), h)
out['corr_Z1_Z2'] = float(np.corrcoef(z1, z2)[0, 1]); out['corr_Z1dd_Z2'] = float(np.corrcoef(dd1, z2)[0, 1])
# blocks of T/8 for an error bar on the mean product
blk = np.array_split(z1*z2, 8); out['mean_Z1Z2_se'] = float(np.std([b.mean() for b in blk])/math.sqrt(8))
tc, v, sg, zc, tb, vb = r206.analyse(t, z1, d1)
i = np.clip(np.searchsorted(t, tc), 1, len(t) - 1)
fr = (tc - t[i-1])/h
z2c = z2[i-1]*(1 - fr) + z2[i]*fr
ec = np.abs(v/z2c); s = np.sign(v*z2c)
rho = np.log(5*np.maximum(tc, 3)/(2*np.pi))/(2*np.pi)
rows = []
tab = {(r['k'], r['rep']): r for r in R['rows']}
for k, th in enumerate(R['thetas']):
    e = math.tan(th)
    rows.append({'eps': e, 'pred_plus': int(np.sum((ec < e) & (s < 0))), 'pred_minus': int(np.sum((ec < e) & (s > 0))),
                 'A': tab[(k, 'A')]['N_off'], 'B': tab[(k, 'B')]['N_off'], 'C': tab[(k, 'C')]['N_off'], 'D': tab[(k, 'D')]['N_off']})
out['first_order'] = rows
# sign bias as a function of the size of the extremum (small |v| = close pair)
q = np.abs(v)*rho**0   # plain value
bins = [0, 0.01, 0.03, 0.1, 0.3, 1, 3, 1e9]
out['sign_bias'] = [{'v_lo': bins[j], 'v_hi': bins[j+1], 'n': int(np.sum((q >= bins[j]) & (q < bins[j+1]))),
                     'frac_same_sign': float(np.mean(s[(q >= bins[j]) & (q < bins[j+1])] > 0)) if np.sum((q >= bins[j]) & (q < bins[j+1])) else None}
                    for j in range(len(bins) - 1)]
def fit(xs, ys):
    xs, ys = np.array(xs), np.array(ys); b, a = np.polyfit(xs, ys, 1)
    res = ys - a - b*xs; se = math.sqrt(np.sum(res**2)/max(len(xs) - 2, 1)/np.sum((xs - xs.mean())**2))
    return float(b), float(se), len(xs)
def slope(pairs):
    p = [(math.log(e), math.log(n)) for e, n in pairs if e <= 0.1 and n >= 10]
    return fit(*zip(*p)) if len(p) >= 3 else None
out['slope_plus'] = slope([(r['eps'], r['A'] + r['C']) for r in rows])
out['slope_minus'] = slope([(r['eps'], r['B'] + r['D']) for r in rows])
c1 = {}
for c in R['controls']:
    if c['ctl'] == 'C1': c1.setdefault(c['eps'], 0); c1[c['eps']] += c['N_off']; nref = c['N_ref']
out['slope_C1'] = slope(sorted(c1.items()))
Nref = R['ref1']['line_zeros']
out['c_hat'] = [{'eps': r['eps'], 'plus': (r['A'] + r['C'])/(2*Nref*r['eps']**1.5), 'minus': (r['B'] + r['D'])/(2*Nref*r['eps']**1.5),
                 'C1': c1[min(c1, key=lambda x: abs(x - r['eps']))]/(2*nref*r['eps']**1.5),
                 'frac_plus': (r['A'] + r['C'])/(2*Nref), 'frac_minus': (r['B'] + r['D'])/(2*Nref)} for r in rows]
# off-line fraction by height window (pairs per zero), eps index 8 and 12, per sign
out['by_height'] = []
for k in (8, 10, 12, 19):
    for nm, reps in (('plus', 'AC'), ('minus', 'BD')):
        cum = np.sum([tab[(k, r)]['N_off_at'] for r in reps], axis=0)
        zz = [np.sum(zc <= x) for x in (T/8, T/4, T/2, T)]
        inc = np.diff(np.concatenate([[0], cum])); dz = np.diff(np.concatenate([[0], zz]))
        out['by_height'].append({'eps': math.tan(R['thetas'][k]), 'sign': nm, 'windows': [0, T/8, T/4, T/2, T],
                                 'pairs_per_zero': [float(a/(2*b)) for a, b in zip(inc, dz)]})
json.dump(out, open(os.path.join(here, '..', '..', 'data', 'study', 'r206_sign.json'), 'w'), indent=1)
print('E[Z1 Z2] = %.4f +- %.4f, predicted %.4f; E[Z1^2] = %.3f; corr(Z1,Z2) = %.3f, corr(Z1\'\',Z2) = %.3f' % (
    out['mean_Z1Z2'], out['mean_Z1Z2_se'], out['pred_Z1Z2'], out['mean_Z1sq'], out['corr_Z1_Z2'], out['corr_Z1dd_Z2']))
print('extremum |v| bin, n, fraction with sign(Z2) = sign(v):'); [print('  ', b) for b in out['sign_bias']]
print('eps   first-order pred +  measured A C | pred -  measured B D | c_hat + - C1')
for r, c in zip(rows, out['c_hat']):
    print('%.5f  %5d  %6.1f %6.1f | %5d  %6.1f %6.1f | %.2f %.2f %.2f' % (r['eps'], r['pred_plus'], r['A'], r['C'], r['pred_minus'], r['B'], r['D'], c['plus'], c['minus'], c['C1']))
print('slopes (eps <= 0.1, N >= 10): plus', out['slope_plus'], 'minus', out['slope_minus'], 'C1', out['slope_C1'])
for b in out['by_height']: print(b)

# 4. The staircase T_1(eps) at first order, for every eps (also below the registered grid): record-low
#    critical defects along the height, per sign; and the tail exponent of the critical defect
#    (Hill estimator: P(eps_c < x) ~ x^a for x < x0, a = 1/mean ln(x0/eps_c)), per sign and for the shifted control.
def records(tc, ec, mask):
    out_, best = [], np.inf
    idx = np.nonzero(mask)[0]
    for j in idx:
        if ec[j] < best:
            best = ec[j]; out_.append({'t': float(tc[j]), 'zero_number': int(np.searchsorted(zc, tc[j])), 'eps_c': float(ec[j])})
    return out_
def hill(e, x0):
    e = e[e < x0]; a = 1/np.mean(np.log(x0/e)); return {'x0': x0, 'n': int(len(e)), 'a': float(a), 'se': float(a/math.sqrt(len(e)))}
out['staircase_plus'] = records(tc, ec, s < 0); out['staircase_minus'] = records(tc, ec, s > 0)
out['hill'] = {'plus': [hill(ec[s < 0], x) for x in (0.03, 0.1)], 'minus': [hill(ec[s > 0], x) for x in (0.03, 0.1)]}
nsh = int(round(137.5/h)); n = len(t) - nsh
m = tc < t[n-1] - 1
xi = z1[nsh:]; i2 = np.clip(np.searchsorted(t, tc[m]), 1, n - 1); f2 = (tc[m] - t[i2-1])/h
xc = xi[i2-1]*(1 - f2) + xi[i2]*f2
ecx = np.abs(v[m]/xc)
out['hill']['C1'] = [hill(ecx, x) for x in (0.03, 0.1)]
out['C1_frac_same_sign'] = float(np.mean(v[m]*xc > 0)); out['family_frac_same_sign'] = float(np.mean(s > 0))
json.dump(out, open(os.path.join(here, '..', '..', 'data', 'study', 'r206_sign.json'), 'w'), indent=1)
print('staircase +theta:'); [print('   t = %8.2f  zero %5d  eps_c = %.5f' % (r['t'], r['zero_number'], r['eps_c'])) for r in out['staircase_plus']]
print('staircase -theta:'); [print('   t = %8.2f  zero %5d  eps_c = %.5f' % (r['t'], r['zero_number'], r['eps_c'])) for r in out['staircase_minus']]
print('Hill exponents', out['hill']); print('fraction same sign: family %.3f, C1 %.3f' % (out['family_frac_same_sign'], out['C1_frac_same_sign']))
