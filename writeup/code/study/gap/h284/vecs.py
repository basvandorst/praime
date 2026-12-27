"""Re-run the same sample (same seed stream) saving the Xi_k vectors, so P5 can be done
in its REGISTERED aggregate form (median over Y of shuffled r2), not only per-Y."""
import sys, os, json, math, random, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
from passlib import block_passages, per_k
SEED = 7281995
pyrng = random.Random(SEED)
out = {}
for Yc, n, tag in ((10**9, 12, 'e9'), (10**10, 24, 'e10')):
    V = []
    for _ in range(n):
        Y = pyrng.randrange(Yc, int(1.2*Yc))
        d = block_passages(Y, 1.0); ks, xi, ab, npk = per_k(d)
        V.append(dict(Y=int(Y), xi=[float(v) for v in xi]))
    out[tag] = V
    print(tag, 'saved', n)
json.dump(out, open('vecs.json','w'))
