"""P8: held-out scale 1e12, 4 random Y, same seed stream position continued."""
import sys, os, json, math, random, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'h280'))
from passlib import block_passages, per_k
pyrng = random.Random(7281995)
for _ in range(12 + 24):            # advance past the main batch exactly
    pyrng.randrange(10**9, int(1.2*10**9))
rows = []
for _ in range(4):
    Y = pyrng.randrange(10**12, int(1.2*10**12))
    d = block_passages(Y, 1.0); ks, xi, ab, npk = per_k(d)
    T = abs(xi.sum()); S2 = math.sqrt((xi**2).sum()); S1 = np.abs(xi).sum()
    rows.append(dict(Y=int(Y), nk=int(len(ks)), r2=float(T/S2), r1=float(T/S1),
                     T=float(T), S2=float(S2), S1=float(S1),
                     S2_Y14=float(S2/Y**0.25), S1_Y13=float(S1/Y**(1/3)),
                     r2_trivial=float(math.sqrt(len(ks)))))
    print(rows[-1])
r2 = np.array([r['r2'] for r in rows]); r1 = np.array([r['r1'] for r in rows])
summ = dict(n=4, r2_med=float(np.median(r2)), r1_med=float(np.median(r1)),
            S2_Y14_med=float(np.median([r['S2_Y14'] for r in rows])),
            S1_Y13_med=float(np.median([r['S1_Y13'] for r in rows])),
            r2_trivial_med=float(np.median([r['r2_trivial'] for r in rows])))
print('HELD OUT', json.dumps(summ))
json.dump(dict(rows=rows, summary=summ), open('heldout2.json','w'), indent=1)
