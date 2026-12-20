import sys, json, math
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x30_gaps/src')
from lib30 import *

JC = 60
MC = 300

def admissible(g1, g2):
    return not (g1 % 3 == g2 % 3 and g1 % 3 != 0)

def jcells():
    return [(a, b) for a in range(2, JC + 1, 2) for b in range(2, JC + 1, 2) if admissible(a, b)]

def scal_from_joint(F):
    t0 = sum(F.values())
    e1 = sum(v * k[0] for k, v in F.items()) / t0
    e2 = sum(v * k[1] for k, v in F.items()) / t0
    s1 = sum(v * k[0] ** 2 for k, v in F.items()) / t0
    s2 = sum(v * k[1] ** 2 for k, v in F.items()) / t0
    e12 = sum(v * k[0] * k[1] for k, v in F.items()) / t0
    eq = sum(v for k, v in F.items() if k[0] == k[1]) / t0
    corr = (e12 - e1 * e2) / math.sqrt((s1 - e1 ** 2) * (s2 - e2 ** 2))
    return {'corr': corr, 'eq': eq, 'mean': e1}

def sieve_hlc(mod, L, S0i, S0z, tail):
    T0, T1a, T1b, T2a, T2b, T11, Teq = mod['S']
    fs = [0.0] * (GMAX + 1)
    for g in range(2, 401, 2):
        fs[g] = mod['M'][g] / T0
    Fs = {k: v / T0 for k, v in mod['J'].items()}
    out = {}
    sc = {'mean': T1a / T0, 'e2': T1b / T0, 's1': T2a / T0, 's2': T2b / T0, 'e12': T11 / T0, 'eq': Teq / T0}
    def corr(d):
        return (d['e12'] - d['mean'] * d['e2']) / math.sqrt((d['s1'] - d['mean'] ** 2) * (d['s2'] - d['e2'] ** 2))
    out['SIEVE'] = {'f': fs, 'F': Fs, 'tailmass': 1 - sum(fs[:MC + 1]), 'corr': corr(sc), 'eq': sc['eq']}
    if not tail:
        return out
    pi2, pz2 = pair2(S0i, L), pair2(S0z, L)
    pi3, pz3 = pair3(S0i, L), pair3(S0z, L)
    d2 = [a - b for a, b in zip(pi2, pz2)]
    d3 = {k: pi3[k] - pz3[k] for k in pi3}
    n2 = 1 + sum(d2)
    n3 = 1 + sum(d3.values())
    f = [(fs[g] + d2[g]) / n2 for g in range(GMAX + 1)]
    F = {k: (v + d3.get(k, 0.0)) / n3 for k, v in Fs.items()}
    c = dict(sc)
    c['mean'] = (sc['mean'] + sum(k[0] * v for k, v in d3.items())) / n3
    c['e2'] = (sc['e2'] + sum(k[1] * v for k, v in d3.items())) / n3
    c['s1'] = (sc['s1'] + sum(k[0] ** 2 * v for k, v in d3.items())) / n3
    c['s2'] = (sc['s2'] + sum(k[1] ** 2 * v for k, v in d3.items())) / n3
    c['e12'] = (sc['e12'] + sum(k[0] * k[1] * v for k, v in d3.items())) / n3
    c['eq'] = (sc['eq'] + sum(v for k, v in d3.items() if k[0] == k[1])) / n3
    tm = (sum(fs) + sum(d2)) / n2 - sum(f[:MC + 1])
    out['HLc'] = {'f': f, 'F': F, 'tailmass': 1 - sum(f[:MC + 1]), 'corr': corr(c), 'eq': c['eq'], 'n2': n2, 'n3': n3}
    return out

def competitors(L, S0i):
    out = {}
    f, F = naive(L, S0i)
    s = scal_from_joint(F)
    out['NAIVE'] = {'f': f, 'F': F, 'tailmass': 1 - sum(f[:MC + 1]), 'corr': s['corr'], 'eq': s['eq']}
    f = normalize1(pair2(S0i, L))
    F = normalize2(pair3(S0i, L))
    s = scal_from_joint(F)
    out['PAIRinf'] = {'f': f, 'F': F, 'tailmass': 1 - sum(f[:MC + 1]), 'corr': s['corr'], 'eq': s['eq']}
    f, F = cramer(L)
    s = scal_from_joint(F)
    out['CRAMER'] = {'f': f, 'F': F, 'tailmass': 1 - sum(f[:MC + 1]), 'corr': s['corr'], 'eq': s['eq']}
    return out

def slim(m):
    return {'f': m['f'][:MC + 1], 'tailmass': m['tailmass'], 'F': {f'{a},{b}': m['F'][a, b] for a, b in jcells()},
            'corr': m['corr'], 'eq': m['eq']}

if __name__ == '__main__':
    out = {}
    S0i = s0(None)
    S0c = {}
    heights = [l.split() for l in open('/home/bas/tien-experimenten/nacht/x30_gaps/data/heights.txt')]
    for tag, path in [a.split('=') for a in sys.argv[2:]]:
        mods = read_model(path)
        for name, Ls in heights:
            L = float(Ls)
            mod = mods[round(L, 6)]
            z = mod['z']
            if z not in S0c:
                S0c[z] = s0(z)
            r = sieve_hlc(mod, L, S0i, S0c[z], True)
            out.setdefault(name, {'L': L})
            out[name]['SIEVE' + tag] = slim(r['SIEVE'])
            out[name]['HLc' + tag] = slim(r['HLc'])
    for name, Ls in heights:
        L = float(Ls)
        for k, v in competitors(L, S0i).items():
            out[name][k] = slim(v)
    json.dump(out, open(sys.argv[1], 'w'))
