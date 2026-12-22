"""Standard error of the 'classes agree' spreads (referee finding 10): the information between consecutive loop gaps
per last-digit loop in [1e12, 1.002e12), computed in 20 blocks of 1e8; the block-to-block scatter gives the standard
error of each loop's value and of the differences between loops (block jackknife of the mean). usage: python3 r178_se.py"""
import math, json, os
import numpy as np
import common as C
import r178

L0, L1, B = 10 ** 12, 10 ** 12 + 2 * 10 ** 9, 10 ** 8
DIG = (1, 3, 7, 9); vals = {a: [] for a in DIG}
for s in range(L0, L1, B):
    P = np.nonzero(C.primes_mask(s, B))[0].astype(np.int64) + s
    for a in DIG:
        acc = {}; r178.add_pairs(acc, np.diff(P[P % 10 == a])); vals[a].append(r178.mi_data(acc)[0])
V = np.array([vals[a] for a in DIG]); n = V.shape[1]
means = V.mean(1); se = V.std(1, ddof=1) / math.sqrt(n)
print('per-block I (20 blocks of 1e8, about 900,000 pairs each): loop means %s, block sd %s' % (np.round(means, 5), np.round(V.std(1, ddof=1), 5)))
print('standard error of each loop\'s mean: %s bits' % np.round(se, 5))
d = V - V.mean(0, keepdims=True)                                   # differences from the four-loop mean per block
print('spread of the four block means: %.5f bits; expected spread for equal loops (se * ~2.1 for the range of 4): %.5f bits' % (means.max() - means.min(), 2.06 * se.mean()))
pairs = [(i, j) for i in range(4) for j in range(i + 1, 4)]
t = [(DIG[i], DIG[j], (V[i] - V[j]).mean() / ((V[i] - V[j]).std(ddof=1) / math.sqrt(n))) for i, j in pairs]
print('paired t per loop pair (difference of per-block values): ' + ', '.join('%d-%d: %+.2f' % x for x in t))
json.dump({'block_means': means.tolist(), 'block_sd': V.std(1, ddof=1).tolist(), 'se': se.tolist(), 'paired_t': t, 'blocks': n},
          open(os.path.join(r178.OUT, 'r178_se.json'), 'w'), indent=1)
