"""Level-2 (across j within k) square-root ratio, measured here so the nested claim is own work."""
import sys, os, json, math, random, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
from passlib import block_passages
pyrng = random.Random(555123)
out = []
for _ in range(3):
    Y = pyrng.randrange(10**10, int(1.2*10**10))
    d = block_passages(Y, 1.0); nar = d['narrow']
    k = d['k'][nar]; B = d['B'][nar]
    rs, r1s = [], []
    for kv in np.unique(k):
        b = B[k == kv]
        if len(b) >= 4:
            rs.append(abs(b.sum())/math.sqrt((b**2).sum()))
            r1s.append(abs(b.sum())/np.abs(b).sum())
    rs = np.array(rs); r1s = np.array(r1s)
    row = dict(Y=int(Y), nk=int(len(rs)), med=float(np.median(rs)),
               frac_in_03_3=float(((rs > 0.3) & (rs < 3)).mean()),
               med_r1=float(np.median(r1s)))
    out.append(row); print(row)
print('level-2 median of medians:', round(float(np.median([o['med'] for o in out])), 4))
json.dump(out, open('levels.json','w'), indent=1)
