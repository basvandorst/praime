import json
from collections import defaultdict
h = json.load(open('hset.json'))
seqs = defaultdict(dict)
for fn in ('fixedg.txt', 'fixedg2.txt', 'fixedg3.txt'):
    for line in open(fn):
        p = line.split(); seqs[' '.join(p[2:])][int(p[1])] = int(p[0])
for fin, fout in (('test_fg_in.txt', 'test_fg_out.txt'), ('test_hs_in.txt', 'test_hs_out.txt')):
    for li, lo in zip(open(fin), open(fout)):
        p = li.split(); seqs[' '.join(p[1:])][int(p[0])] = int(lo)
st = lambda r: 'S' if r < 0 else r % 2
def strict_period(seq, start, maxP):
    xs = [n for n in sorted(seq) if n >= start]
    for P in range(1, maxP + 1):
        ok = True; c = 0
        for n in xs:
            if n + P not in seq: continue
            if st(seq[n]) != st(seq[n + P]): ok = False; break
            c += 1
        if ok and c >= 2 * P: return P
    return None
def shift_viol(seq, P, lo, hi):
    v = c = 0
    for n in range(lo, hi - P + 1):
        if n in seq and n + P in seq:
            c += 1; v += st(seq[n]) != st(seq[n + P])
    return v, c
out = {'H1': {}, 'H2': {}, 'H3': {}}
tv = tc = 0
for k, L in h['new'].items():
    v, c = shift_viol(seqs[k], 16 * L, 60, 700); tv += v; tc += c
out['H1'] = {'violations': tv, 'checked': tc, 'pass': tv == 0}
rows = []; div_fail = []
for k, L in h['new'].items():
    P = strict_period({n: r for n, r in seqs[k].items() if 60 <= n <= 700}, 60, 213)
    if P and (16 * L) % P: div_fail.append((k, L, P))
    if L <= 9:
        m = P
        while m and m % 2 == 0: m //= 2
        rows.append((k, L, P, m == L, P is not None and P // L in (8, 16) and P % L == 0))
frac = sum(1 for r in rows if r[3]) / len(rows)
out['H2'] = {'n_small_L': len(rows), 'frac_oddpart_eq_L': frac, 'all_ratio_8_16': all(r[4] for r in rows), 'period_not_dividing_16L': div_fail,
             'pass': frac >= 0.9 and all(r[4] for r in rows) and not div_fail, 'exceptions': [r for r in rows if not (r[3] and r[4])]}
h3 = {}
for k, L in h['old_long'].items():
    v, c = shift_viol(seqs[k], 16 * L, 60, 900)
    s8 = shift_viol(seqs[k], 8 * L, 60, 900)
    h3[k] = {'L': L, 'viol16L': v, 'checked': c, 'viol8L': s8[0], 'checked8L': s8[1]}
out['H3'] = {'per_g': h3, 'pass': all(x['viol16L'] == 0 for x in h3.values()) and sum(1 for x in h3.values() if x['viol8L'] == 0 and x['checked8L'] >= 2 * 8 * x['L']) >= 6}
print(json.dumps(out, indent=1))
json.dump(out, open('eval_r6.json', 'w'), indent=1)
