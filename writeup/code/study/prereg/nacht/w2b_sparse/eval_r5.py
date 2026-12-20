import json
from collections import defaultdict
from pyddf import factor_count, from_exps
d = json.load(open('fixedg_periods2.json'))
seqs = defaultdict(dict)
for fn in ('fixedg.txt', 'fixedg2.txt', 'fixedg3.txt'):
    for line in open(fn):
        p = line.split(); seqs[' '.join(p[2:])][int(p[1])] = int(p[0])
for fin, fout in (('test_fg_in.txt', 'test_fg_out.txt'), ('test_fg2_in.txt', 'test_fg2_out.txt')):
    for li, lo in zip(open(fin), open(fout)):
        p = li.split(); seqs[' '.join(p[1:])][int(p[0])] = int(lo)
viol = []; checked = 0
for k, v in d.items():
    for ns, par in v['pred'].items():
        r = seqs[k][int(ns)]
        got = 'S' if r < 0 else r % 2
        checked += 1
        if got != par: viol.append((k, int(ns), par, got))
conf = []
for k, n, par, got in viol[:50]:
    r = factor_count(from_exps([n] + list(map(int, k.split()))))
    g2 = 'S' if r < 0 else r % 2
    if g2 != par: conf.append((k, n, par, g2))
def strict_period(seq, start, maxP):
    xs = [n for n in sorted(seq) if n >= start]
    for P in range(1, maxP + 1):
        ok = True; c = 0
        for n in xs:
            if n + P not in seq: continue
            a, b = seq[n], seq[n + P]
            if (a < 0) != (b < 0) or (a >= 0 and a % 2 != b % 2): ok = False; break
            c += 1
        if ok and c >= 2 * P: return P
    return None
changed = {}
for k, v in d.items():
    if v['P'] is None: continue
    P2 = strict_period(seqs[k], 60, 280)
    if P2 != v['P']: changed[k] = (v['P'], P2)
out = {'G1S': {'checked': checked, 'violations': len(viol), 'confirmed_of_first50': len(conf), 'by_g': {}}, 'G3_changed': changed}
for k, n, par, got in viol: out['G1S']['by_g'][k] = out['G1S']['by_g'].get(k, 0) + 1
print(json.dumps(out, indent=1))
json.dump(out, open('eval_r5.json', 'w'), indent=1)
