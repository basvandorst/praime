import sys, json, math
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x30_gaps/src')
from lib30 import read_counts
from pred30 import jcells, MC, JC

def dscal(rows):
    nt = sum(r[4] for r in rows); a1 = sum(r[5] for r in rows); b1 = sum(r[6] for r in rows)
    a2 = sum(r[7] for r in rows); b2 = sum(r[8] for r in rows); ab = sum(r[9] for r in rows); eq = sum(r[10] for r in rows)
    m1, m2 = a1 / nt, b1 / nt
    corr = (ab / nt - m1 * m2) / math.sqrt((a2 / nt - m1 ** 2) * (b2 / nt - m2 ** 2))
    return corr, eq / nt, nt, m1

def jack(C, idx):
    n = len(C)
    if n < 10:
        return None
    full = dscal(C)[idx]
    vals = [dscal(C[:i] + C[i + 1:])[idx] for i in range(n)]
    mean = sum(vals) / n
    return math.sqrt((n - 1) / n * sum((v - mean) ** 2 for v in vals))

def evaluate(counts_path, pred, name, models):
    H, J, C = read_counts(counts_path)
    C = [r for r in C if r[1] > 0]
    npairs = sum(H)
    corr, eq, nt, mean = dscal(C)
    sc = 1 / math.sqrt(nt)
    se = math.sqrt(eq * (1 - eq) / nt)
    jc, je = jack(C, 0), jack(C, 1)
    cells = jcells()
    ntrip_tot = nt
    p = [H[g] / npairs for g in range(len(H))]
    res = {'name': name, 'npairs': npairs, 'ntrip': nt, 'corr': corr, 'eq': eq, 'sig_corr': sc, 'sig_eq': se,
           'jack_corr': jc, 'jack_eq': je, 'mean_gap': mean, 'models': {}}
    obs_tail = sum(H[MC + 2:])
    for mname in models:
        m = pred[name][mname]
        f = m['f']
        chiM = 0.0
        for g in range(2, MC + 1, 2):
            E = npairs * f[g]
            chiM += (H[g] - E) ** 2 / E
        Et = npairs * m['tailmass']
        chiM += (obs_tail - Et) ** 2 / Et
        chiJ = chiD = 0.0
        for a, b in cells:
            O = J[a, b]
            E = ntrip_tot * m['F'][f'{a},{b}']
            chiJ += (O - E) ** 2 / E
            R = m['F'][f'{a},{b}'] / (f[a] * f[b])
            E2 = ntrip_tot * p[a] * p[b] * R
            chiD += (O - E2) ** 2 / E2
        res['models'][mname] = {'chiM': chiM, 'dofM': MC // 2 + 1, 'chiJ': chiJ, 'chiD': chiD, 'dofJ': len(cells),
                                'corr': m['corr'], 'eq': m['eq'], 'zcorr': (m['corr'] - corr) / sc, 'zeq': (m['eq'] - eq) / se}
    return res

if __name__ == '__main__':
    pred = json.load(open(sys.argv[1]))
    models = sys.argv[2].split(',')
    for arg in sys.argv[3:]:
        name, path = arg.split('=')
        r = evaluate(path, pred, name, models)
        print(f"## {name}  pairs {r['npairs']}  corr {r['corr']:.6f} (sig {r['sig_corr']:.2e}, jack {r['jack_corr']})  eq {r['eq']:.6f} (sig {r['sig_eq']:.2e}, jack {r['jack_eq']})")
        for mn, v in r['models'].items():
            print(f"  {mn:10s} chiM/dof {v['chiM']/v['dofM']:10.3f}  chiJ/dof {v['chiJ']/v['dofJ']:10.3f}  chiD/dof {v['chiD']/v['dofJ']:10.3f}  corr {v['corr']:.6f} z {v['zcorr']:8.2f}  eq {v['eq']:.6f} z {v['zeq']:8.2f}")
        json.dump(r, open(path.replace('.txt', '') + '_eval.json', 'w'))
