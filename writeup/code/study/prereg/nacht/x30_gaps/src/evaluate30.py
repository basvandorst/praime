import sys, json, math
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x30_gaps/src')
from eval30 import evaluate

D = '/home/bas/tien-experimenten/nacht/x30_gaps/'
FR = json.load(open(D + 'PREDICTIONS_x30.json'))
pred = json.load(open(D + 'data/pred_frozen.json'))
P = FR['primary']
comps = FR['competitors']
models = [P, FR['sampling_alt'], FR['zdrift_alt']] + comps
dof = FR['dof']
rows = {}
for w in ['2e17', '7e18', '1.5e19']:
    path = D + f'data/blind_{w}.txt'
    r = evaluate(path, pred, w, models)
    t = FR['tolerances'][w]
    m = r['models']
    v = {}
    v['R1'] = m['CRAMER']['chiD'] / dof['D'] > 50 and abs(r['corr']) / r['sig_corr'] > 50
    v['R2'] = m[P]['chiD'] <= t['tol_D']
    v['R3'] = m[P]['chiJ'] <= t['tol_J']
    v['R4'] = m[P]['chiM'] <= t['tol_M']
    v['R5'] = abs(m[P]['corr'] - r['corr']) <= t['tol_corr']
    v['R6'] = abs(m[P]['eq'] - r['eq']) <= t['tol_eq']
    ok7 = True
    for X in 'DJ':
        e = m[P]['chi' + X] - dof[X]
        for c in ['NAIVE', 'PAIRinf', 'CRAMER']:
            ok7 = ok7 and e < (m[c]['chi' + X] - dof[X]) / 10
    ok7 = ok7 and abs(m[P]['corr'] - r['corr']) < abs(m['NAIVE']['corr'] - r['corr']) / 5
    v['R7'] = ok7
    v['R8'] = m[P]['chiD'] <= dof['D'] + 3 * math.sqrt(2 * dof['D'])
    rows[w] = {'eval': r, 'tol': t, 'verdict': v}
verd = {}
for R in ['R1', 'R2', 'R3', 'R4', 'R5', 'R6', 'R7']:
    n = sum(rows[w]['verdict'][R] for w in rows)
    verd[R] = {'passed_windows': n, 'PASS': n == 3}
n8 = sum(rows[w]['verdict']['R8'] for w in rows)
verd['R8'] = {'passed_windows': n8, 'PASS': n8 >= 2}
json.dump({'rows': rows, 'verdict': verd}, open(D + 'data/blind_eval.json', 'w'), indent=1)
out = ['# X30 blind evaluation (registered evaluate30.py)', '']
for w, x in rows.items():
    r, t = x['eval'], x['tol']
    out.append(f"## {w}: pairs {r['npairs']}, triples {r['ntrip']}, data corr {r['corr']:.6f} (sig {r['sig_corr']:.2e}, jackknife {r['jack_corr']:.2e}), data eq {r['eq']:.6f} (sig {r['sig_eq']:.2e}, jackknife {r['jack_eq']:.2e})")
    out.append(f"tol_M {t['tol_M']:.1f} (dof {dof['M']}), tol_J {t['tol_J']:.1f}, tol_D {t['tol_D']:.1f} (dof {dof['D']}), tol_corr {t['tol_corr']:.2e}, tol_eq {t['tol_eq']:.2e}")
    out.append('')
    out.append('| model | chiM | chiJ | chiD | corr | corr-data | eq | eq-data |')
    out.append('|---|---|---|---|---|---|---|---|')
    for mn, mv in r['models'].items():
        out.append(f"| {mn} | {mv['chiM']:.1f} | {mv['chiJ']:.1f} | {mv['chiD']:.1f} | {mv['corr']:.6f} | {mv['corr']-r['corr']:+.2e} | {mv['eq']:.6f} | {mv['eq']-r['eq']:+.2e} |")
    out.append('')
    out.append('verdicts: ' + ', '.join(f"{k} {'PASS' if b else 'FAIL'}" for k, b in x['verdict'].items()))
    out.append('')
out.append('## Rules')
for R, x in verd.items():
    out.append(f"* {R}: {x['passed_windows']}/3 windows -> {'PASS' if x['PASS'] else 'FAIL'}")
open(D + 'data/blind_eval.md', 'w').write('\n'.join(out) + '\n')
print('\n'.join(out))
