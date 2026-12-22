"""Round 198: evaluate the registered pass rules R1-R4 on r198.json (no new computation). usage: python3 r198_rules.py"""
import os, json, math
import numpy as np
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'data', 'study')
res = json.load(open(os.path.join(OUT, 'r198.json'))); names = list(res['objects']); out = {}
# R1
r1 = {}
for nm in names:
    rows = [r for r in res['objects'][nm] if r['delta'] <= 3]
    fails = [(r['delta'], r['V'], r['D'], r['SE']) for r in rows if abs(r['V'] - r['D']) > max(3 * r['SE'], 0.1 * r['D'])]
    reg = [r for r in rows if abs(r['delta'] * 20 - round(r['delta'] * 20)) < 1e-9]
    mean_ratio = float(np.mean([r['V'] / r['D'] - 1 for r in reg]))
    worst = max(rows, key=lambda r: abs(r['V'] - r['D']) / max(3 * r['SE'], 0.1 * r['D']))
    r1[nm] = {'fails': fails, 'n': len(rows), 'mean_ratio_minus_1': mean_ratio, 'n_regular': len(reg), 'pass': not fails and abs(mean_ratio) <= 0.03,
              'worst': {'delta': worst['delta'], 'V': worst['V'], 'D': worst['D'], 'SE': worst['SE']},
              'drift_halves': {str(r['delta']): r['halves'] for r in rows if r['delta'] in (0.1, 0.5, 1.0, 2.0, 3.0)}}
out['R1'] = r1
# R2
r2 = {}
for nm in names:
    rows = {r['delta']: r for r in res['objects'][nm]}; det = {}
    for d in (0.5, 1.0, 2.0, 3.0):
        r = rows[d]; det[str(d)] = {'z': (r['V'] - r['S']) / r['SE'], 'gap_over_D': abs(r['V'] - r['S']) / r['D'], 'pass': abs(r['V'] - r['S']) > 3 * r['SE'] and abs(r['V'] - r['S']) > 0.2 * r['D']}
    r = rows[0.1]; det['0.1'] = {'z': (r['V'] - r['S']) / r['SE'], 'gap_over_D': abs(r['V'] - r['S']) / r['D'], 'rule': nm == 'zeta', 'pass': (r['V'] - r['S']) > 3 * r['SE'] if nm == 'zeta' else None}
    r2[nm] = {'detail': det, 'pass': all(v['pass'] for v in det.values() if v['pass'] is not None)}
out['R2'] = r2
# R3
rule3 = {('zeta', 1), ('zeta', 2), ('chi3', 1), ('chi4', 2), ('chi5', 1), ('chi7', 1), ('chi7', 2)}
r3 = []
for c in res['corners']:
    inrule = (c['name'], c['delta0']) in rule3
    ok = (c['J'] != 0 and math.copysign(1, c['jump']) == math.copysign(1, c['J']) and 0.5 * abs(c['J']) <= abs(c['jump']) <= 1.5 * abs(c['J'])) if c['J'] != 0 else None
    r3.append({**c, 'in_rule': inrule, 'pass': ok})
out['R3'] = {'rows': r3, 'pass': all(r['pass'] for r in r3 if r['in_rule'])}
# R4
cr = res['cross']; five = (0.1, 0.5, 1.0, 2.0, 3.0)
absc = [(abs(complex(c['re'], c['im'])), c['a'], c['b'], c['delta']) for c in cr if c['delta'] in five]
zs = [abs(c['z_re']) for c in cr] + [abs(c['z_im']) for c in cr if c['z_im'] != 0.0]
nz = sum(1 for z in zs if z > 3)
Q = [(math.hypot(q['ratio_re'], q['ratio_im']), q['name'], q['delta']) for q in res['Q'] if q['delta'] in five]
out['R4'] = {'max_abs_c_five': max(absc), 'n_entries_z': len(zs), 'n_z_over_3': nz, 'frac_z_over_3': nz / len(zs), 'max_abs_c_all': max(abs(complex(c['re'], c['im'])) for c in cr),
             'max_Q_ratio_five': max(Q), 'pass': max(absc)[0] <= 0.05 and nz / len(zs) <= 0.03 and max(Q)[0] <= 0.05,
             'top_z': sorted(cr, key=lambda c: -max(abs(c['z_re']), abs(c['z_im'])))[:5]}
json.dump(out, open(os.path.join(OUT, 'r198_rules.json'), 'w'), indent=1)
for k in ('R1', 'R2'):
    print(k, {nm: out[k][nm]['pass'] for nm in names})
    if k == 'R1':
        print('  mean ratio-1:', {nm: round(out[k][nm]['mean_ratio_minus_1'], 4) for nm in names})
        print('  fails:', {nm: out[k][nm]['fails'] for nm in names if out[k][nm]['fails']})
    else:
        print('  z at 0.1:', {nm: round(out[k][nm]['detail']['0.1']['z'], 1) for nm in names}, 'min z at 0.5..3:', min(v['z'] for nm in names for d, v in out[k][nm]['detail'].items() if d != '0.1'))
print('R3', out['R3']['pass'], [(r['name'], r['delta0'], round(r['jump'], 3), round(r['J'], 3), r['pass']) for r in r3 if r['in_rule']])
print('R3 exploratory', [(r['name'], r['delta0'], round(r['jump'], 3), round(r['J'], 3)) for r in r3 if not r['in_rule']])
print('R4', out['R4']['pass'], 'max|c| five:', out['R4']['max_abs_c_five'], 'z>3: %d of %d (%.1f%%)' % (nz, len(zs), 100 * nz / len(zs)), 'max Q:', out['R4']['max_Q_ratio_five'])
print('top z:', [(c['a'], c['b'], c['delta'], round(c['z_re'], 1), round(c['z_im'], 1)) for c in out['R4']['top_z']])

# ---- derived from r198_check.json (window expectation from the zeros) ----
chk_path = os.path.join(OUT, 'r198_check.json')
if os.path.exists(chk_path):
    chk = json.load(open(chk_path)); der = {'V_window_tail': {}, 'cross_top': [], 'near_pairs': {}}
    print('V - E_window - (D - diag_T)  [the tail of the zeros above T = 1000 taken as the diagonal]:')
    for nm, rows in chk['window']['V'].items():
        der['V_window_tail'][nm] = [{'delta': r['delta'], 'tail': r['D'] - r['diag_T'], 'resid': r['V'] - r['E_window'] - (r['D'] - r['diag_T']),
                                     'registered_tol': 0.01 * r['D'] + r['trunc_bound'], 'V_minus_E': r['V_minus_E']} for r in rows]
        print('  %s: ' % nm + ' '.join('%.1f: %+.5f (tail %.4f)' % (x['delta'], x['resid'], x['tail']) for x in der['V_window_tail'][nm]))
    der['max_abs_resid'] = max(abs(x['resid']) for v in der['V_window_tail'].values() for x in v)
    der['registered_consistency_fails'] = [(nm, x['delta']) for nm, v in der['V_window_tail'].items() for x in v if abs(x['V_minus_E']) > x['registered_tol']]
    cr = chk['window']['cross']; der['cross_max_abs_diff'] = max(x['abs_diff'] for x in cr); der['Q_max_abs_diff'] = max(x['abs_diff'] for x in chk['window']['Q'])
    der['cross_n_over_005'] = sum(x['abs_meas'] > 0.05 for x in cr); der['cross_n'] = len(cr)
    top = sorted(cr, key=lambda x: -x['abs_meas'])[:6]; der['cross_top'] = top
    # near-coincident low zeros of the two L-functions of each top pair (ordinates of both signs, |gamma| < 40)
    zc = os.path.join('/home/bas/.claude/jobs/984f6317/tmp/r198', 'r198_zeros_cache.npz')
    if os.path.exists(zc):
        import r198
        z = dict(np.load(zc)); LD = {'chi3': 'lfuncreate(-3)', 'chi4': 'lfuncreate(-4)', 'chi5': 'lfuncreate(5)', 'chi7': 'lfuncreate(-7)',
              'chi5c': ('lfuncreate([znstar(5,1),[1]])', 'lfuncreate([znstar(5,1),[3]])'), 'chi7c3': ('lfuncreate([znstar(7,1),[2]])', 'lfuncreate([znstar(7,1),[4]])'),
              'chi7c6': ('lfuncreate([znstar(7,1),[1]])', 'lfuncreate([znstar(7,1),[5]])')}
        def allz(nm):
            if nm == 'zeta':
                zz = np.loadtxt(os.path.join(OUT, '..', 'riemann', 'zeros_40000_flint.txt'))[:200]; return np.concatenate([-zz[::-1], zz])
            if isinstance(LD[nm], str):
                zp = z[LD[nm]]; return np.concatenate([-zp[::-1], zp])
            return np.concatenate([-z[LD[nm][1]][::-1], z[LD[nm][0]]])
        for x in top:
            za, zb = allz(x['a']), allz(x['b']); za = za[np.abs(za) < 40]; zb = zb[np.abs(zb) < 40]
            d = np.abs(za[:, None] - zb[None, :]); i, j = np.unravel_index(np.argmin(d), d.shape)
            pairs = sorted([(float(abs(za[p] - zb[q])), float(za[p]), float(zb[q])) for p in range(len(za)) for q in range(len(zb)) if abs(za[p] - zb[q]) < 0.25])
            der['near_pairs']['%s_%s' % (x['a'], x['b'])] = pairs[:6]
            print('  %s x %s (delta %.1f, c_meas %.3f%+.3fi, window %.3f%+.3fi): closest ordinates below 40: ' % (x['a'], x['b'], x['delta'], x['c_meas_re'], x['c_meas_im'], x['c_window_re'], x['c_window_im'])
                  + ', '.join('(%.3f, %.3f: gap %.3f)' % (g1, g2, g) for g, g1, g2 in pairs[:4]))
    print('max |V - E_window - tail| = %.1e; registered consistency tolerance failed at %d of 40 (its truncation bound was too small by the tail)' % (der['max_abs_resid'], len(der['registered_consistency_fails'])))
    print('cross: max |c_meas - c_window| = %.1e over %d entries, |c_meas| > 0.05 at %d; Q: max diff %.1e' % (der['cross_max_abs_diff'], der['cross_n'], der['cross_n_over_005'], der['Q_max_abs_diff']))
    out['derived'] = der
    json.dump(out, open(os.path.join(OUT, 'r198_rules.json'), 'w'), indent=1)
