import sys
from collections import defaultdict
seqs = defaultdict(dict)
for line in open(sys.argv[1]):
    p = list(map(int, line.split()))
    r, n, g = p[0], p[1], tuple(p[2:])
    seqs[g][n] = r
def period(seq, ns, start):
    xs = [n for n in ns if n >= start]
    for P in range(1, 200):
        ok = True; checked = 0
        for n in xs:
            if n + P in seq:
                a, b = seq[n], seq[n + P]
                if a < 0 or b < 0: continue
                checked += 1
                if a % 2 != b % 2: ok = False; break
        if ok and checked > 2 * P: return P
    return None
for g, seq in seqs.items():
    ns = sorted(seq)
    res = []
    for start in (ns[0], 2 * g[0] + 1, 40, 100):
        res.append(period(seq, ns, start))
    nsq = sum(1 for n in ns if seq[n] < 0)
    print(g, 'period from start/2deg+1/40/100:', res, 'nonsqfree', nsq)
