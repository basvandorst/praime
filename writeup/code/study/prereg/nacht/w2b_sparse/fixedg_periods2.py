import json
from collections import defaultdict, Counter
seqs = defaultdict(dict)
for fn in ('fixedg.txt', 'fixedg2.txt', 'fixedg3.txt'):
    for line in open(fn):
        p = line.split(); seqs[' '.join(p[2:])][int(p[1])] = int(p[0])
for li, lo in zip(open('test_fg_in.txt'), open('test_fg_out.txt')):
    p = li.split(); seqs[' '.join(p[1:])][int(p[0])] = int(lo)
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
out = {}
for k, seq in seqs.items():
    P = strict_period(seq, 60, 180)
    pred = {}
    if P:
        for n in range(601, 901):
            m = n
            while m > 600: m -= P
            pred[n] = 'S' if seq[m] < 0 else seq[m] % 2
    out[k] = {'P': P, 'pred': pred}
json.dump(out, open('fixedg_periods2.json', 'w'))
print(Counter(v['P'] for v in out.values()))
print('pairs', sum(len(v['pred']) for v in out.values()))
