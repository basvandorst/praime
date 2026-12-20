import json
from collections import defaultdict
seqs = defaultdict(dict)
for fn in ('fixedg.txt', 'fixedg2.txt', 'fixedg3.txt'):
    for line in open(fn):
        p = list(map(int, line.split()))
        seqs[tuple(p[2:])][p[1]] = p[0]
def period(seq, start, maxP):
    xs = [n for n in sorted(seq) if n >= start]
    for P in range(1, maxP + 1):
        ok = True; checked = 0
        for n in xs:
            if n + P in seq:
                a, b = seq[n], seq[n + P]
                if a < 0 or b < 0: continue
                checked += 1
                if a % 2 != b % 2: ok = False; break
        if ok and checked >= 2 * P: return P
    return None
out = {}
for g, seq in seqs.items():
    P = period(seq, 60, 100)
    pred = {}
    if P:
        for n in range(301, 601):
            m = n
            while m > 300: m -= P
            while m >= 60 and seq.get(m, -1) < 0: m -= P
            if m >= 60: pred[n] = seq[m] % 2
    out[' '.join(map(str, g))] = {'P': P, 'pred': pred}
json.dump(out, open('fixedg_periods.json', 'w'))
from collections import Counter
print('g count', len(out), Counter(v['P'] for v in out.values()))
print('predicted (g,n) pairs', sum(len(v['pred']) for v in out.values()))
