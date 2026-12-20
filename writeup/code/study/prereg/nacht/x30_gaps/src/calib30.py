import sys, json, math
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x30_gaps/src')
from eval30 import evaluate
from pred30 import jcells, MC

D = '/home/bas/tien-experimenten/nacht/x30_gaps/data/'
INFL_CORR = 1.10
INFL_EQ = 1.25
BLIND = {'2e17': 2 * 10 ** 17, '7e18': 7 * 10 ** 18, '1.5e19': 15 * 10 ** 18}
CAL = {'1e13': 'calib_10000000000000.txt', '1e15': 'calib_1000000000000000.txt', '1e17': 'calib_100000000000000000.txt',
       '1e18': 'calib_1000000000000000000.txt', '1e19c': 'calib_10000000000000000000.txt', '1e19f': 'calib_full_1e19.txt'}

def delta(a, b, N):
    dm = N * sum((a['f'][g] - b['f'][g]) ** 2 / a['f'][g] for g in range(2, MC + 1, 2)) + N * (a['tailmass'] - b['tailmass']) ** 2 / a['tailmass']
    dj = N * sum((a['F'][k] - b['F'][k]) ** 2 / a['F'][k] for k in a['F'])
    dd = 0.0
    for k in a['F']:
        g1, g2 = map(int, k.split(','))
        ra = a['F'][k] / (a['f'][g1] * a['f'][g2])
        rb = b['F'][k] / (b['f'][g1] * b['f'][g2])
        e = N * a['F'][k]
        dd += e * (ra / rb - 1) ** 2
    return {'M': dm, 'J': dj, 'D': dd}

def main(predfile, P, B, Z, out):
    pred = json.load(open(predfile))
    comps = ['SIEVE' + P[3:], 'NAIVE', 'PAIRinf', 'CRAMER', 'HLc113', 'SIEVE113']
    models = [P, B, Z] + comps
    cal = {}
    for name, f in CAL.items():
        cal[name] = evaluate(D + f, pred, name, models)
    dof = {'M': MC // 2 + 1, 'J': len(jcells()), 'D': len(jcells())}
    kap = {}
    for X in 'MJD':
        kap[X] = max(max(0.0, (cal[n]['models'][P]['chi' + X] - dof[X] - 2 * math.sqrt(2 * dof[X]))) / (cal[n]['npairs']) for n in cal)
    cc = {}
    for s, sig in [('corr', 'sig_corr'), ('eq', 'sig_eq')]:
        infl = INFL_CORR if s == 'corr' else INFL_EQ
        cc[s] = max(max(0.0, abs(cal[n]['models'][P][s] - cal[n][s]) - 2 * infl * cal[n][sig]) for n in cal)
    tol = {}
    for w, X0 in BLIND.items():
        L = pred[w]['L']
        N = 1e11 / L
        p, b, z = pred[w][P], pred[w][B], pred[w][Z]
        us, uz = delta(p, b, N), delta(p, z, N)
        t = {'L': L, 'N_expected': N}
        for X in 'MJD':
            U = us[X] + uz[X] + kap[X] * N
            t['U_' + X] = U
            t['tol_' + X] = dof[X] + 3 * math.sqrt(2 * dof[X]) + 2 * U
        sc = INFL_CORR / math.sqrt(N)
        se = INFL_EQ * math.sqrt(p['eq'] * (1 - p['eq']) / N)
        for s, sig in [('corr', sc), ('eq', se)]:
            u = math.sqrt((p[s] - b[s]) ** 2 + (p[s] - z[s]) ** 2)
            t['sig_' + s] = sig
            t['u_' + s] = u
            t['tol_' + s] = 3 * math.sqrt(sig ** 2 + u ** 2) + cc[s]
        t['pred'] = {m: {'corr': pred[w][m]['corr'], 'eq': pred[w][m]['eq']} for m in models}
        tol[w] = t
    json.dump({'primary': P, 'sampling_alt': B, 'zdrift_alt': Z, 'competitors': comps, 'dof': dof, 'kappa': kap, 'c_cal': cc,
               'calibration': cal, 'tolerances': tol}, open(out, 'w'), indent=1)
    print('dof', dof, 'kappa', kap, 'c_cal', cc)
    for n, r in cal.items():
        m = r['models']
        print(f"cal {n:6s} N {r['npairs']:.3e} " + ' | '.join(f"{k}: M {m[k]['chiM']/dof['M']:.3f} J {m[k]['chiJ']/dof['J']:.3f} D {m[k]['chiD']/dof['D']:.3f} zc {m[k]['zcorr']:.2f} ze {m[k]['zeq']:.2f}" for k in [P, B, Z, comps[0]]))
    for w, t in tol.items():
        print(w, {k: (round(v, 6) if isinstance(v, float) else v) for k, v in t.items() if k != 'pred'})

if __name__ == '__main__':
    main(*sys.argv[1:6])
