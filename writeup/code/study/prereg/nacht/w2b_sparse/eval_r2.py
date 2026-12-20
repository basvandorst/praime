import json, math
from collections import defaultdict
from pent_model import wloc
from pyddf import factor_count, from_exps
out = {}
d = json.load(open('fixedg_periods.json'))
seqs = defaultdict(dict)
for fn in ('fixedg.txt', 'fixedg2.txt', 'fixedg3.txt'):
    for line in open(fn):
        p = list(map(int, line.split()))
        seqs[' '.join(map(str, p[2:]))][p[1]] = p[0]
for li, lo in zip(open('test_fg_in.txt'), open('test_fg_out.txt')):
    p = list(map(int, li.split()))
    seqs[' '.join(map(str, p[1:]))][p[0]] = int(lo)
viol = []; checked = 0
for key, v in d.items():
    for ns, par in v['pred'].items():
        n = int(ns); r = seqs[key][n]
        if r < 0: continue
        checked += 1
        if r % 2 != par: viol.append((key, n))
conf = [(k, n) for k, n in viol if factor_count(from_exps([n] + list(map(int, k.split())))) % 2 != d[k]['pred'][str(n)]]
out['G1'] = {'checked': checked, 'violations': len(viol), 'confirmed': len(conf), 'examples': conf[:10]}
def period(seq, start, maxP):
    xs = [n for n in sorted(seq) if n >= start]
    for P in range(1, maxP + 1):
        ok = True; c = 0
        for n in xs:
            if n + P in seq:
                a, b = seq[n], seq[n + P]
                if a < 0 or b < 0: continue
                c += 1
                if a % 2 != b % 2: ok = False; break
        if ok and c >= 2 * P: return P
    return None
found = {k: period(seqs[k], 60, 180) for k in d}
none_keys = [k for k, v in d.items() if v['P'] is None]
nf = sum(1 for k in none_keys if found[k])
allP = [p for p in found.values() if p]
out['G2'] = {'none_g': len(none_keys), 'found_le180': nf, 'pass_a': nf >= 26, 'periods_found': sorted(allP), 'non_mult4': [p for p in allP if p % 4], 'pass_b': all(p % 4 == 0 for p in allP),
            'none_g_periods': {k: found[k] for k in none_keys}, 'changed_from_train': {k: (d[k]['P'], found[k]) for k in d if d[k]['P'] and found[k] != d[k]['P']}}
for w in (5, 7, 9, 15):
    st = [0, 0.0, 0.0]; fr = defaultdict(lambda: [0, 0])
    for li, lo in zip(open('test_w%d_in.txt' % w), open('test_w%d_out.txt' % w)):
        ex = list(map(int, li.split())); r = int(lo); n = ex[0]
        if r < 0: continue
        fr[n % 8][r % 2] += 1
        if r % 2 == 0: continue
        g = 0
        for e in ex: g = math.gcd(g, e)
        if g != 1: continue
        p = 8.0 / n * wloc(ex[:-1], n)
        st[0] += r == 1; st[1] += p; st[2] += p * (1 - p)
    ratio = st[0] / st[1]; se = math.sqrt(st[2]) / st[1]; tol = 3 * math.sqrt(se ** 2 + 0.01 ** 2)
    f = {k: v[1] / sum(v) for k, v in sorted(fr.items())}
    out['W1_w%d' % w] = {'obs': st[0], 'exp': round(st[1], 1), 'ratio': round(ratio, 4), 'tol': round(tol, 4), 'pass': abs(ratio - 1) <= tol}
    out['W2_w%d_oddfrac' % w] = {k: round(x, 4) for k, x in f.items()}
f7 = out['W2_w7_oddfrac']
w2 = f7[0] <= 0.48 and f7[4] >= 0.52 and all(abs(x) <= 0.03 for x in (f7[0] + f7[4] - 1, f7[1] + f7[3] - 1, f7[5] + f7[7] - 1))
w2 = w2 and all(abs(x - 0.5) <= 0.03 for w in (9, 15) for x in out['W2_w%d_oddfrac' % w].values())
out['W2_pass'] = w2
json.dump(out, open('eval_r2.json', 'w'), indent=1, default=str)
print(json.dumps(out, indent=1, default=str))
