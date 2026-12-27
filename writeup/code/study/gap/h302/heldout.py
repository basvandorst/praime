"""Held-out scale Y = 1e12. Verdict hashed first (REGISTERED.sha256)."""
import sys, os, json, math, random
import numpy as np
_D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _D)
from main import analyse
from blocks import harm, mstar

SEED = 4410271
pyrng = random.Random(SEED)
rows = []
for i in range(3):
    Y = pyrng.randrange(10**12, int(1.05 * 10**12))
    r = analyse(Y, 1.0, 2.0, 'e12_r%d' % i)
    r.pop('Tm')
    rows.append(r)
    print('e12 %d Y=%d T1=%.2f nN=%d sqrt=%.1f Y13=%.1f  H1 P3=%.3f  H2 floor=%.3f  '
          'H3 S/G=%.3f  H4 W/Y13=%.4f'
          % (i, Y, r['T1'], r['nN'], r['sqrt_nN'], r['Y13'], r['P3_ratio'],
             r['P2_med_over_sqrtnN'], r['P4_SoverG'], r['W_over_Y13']), flush=True)
d, _ = harm(10**12, 1.0, 2.0, mmax=4)
ms = mstar(d, None)
print('H6 m* at 1e12 = %d  (derived Y^(1/6) = %.1f)' % (ms, (10**12) ** (1 / 6)))
json.dump(dict(rows=rows, mstar_e12=ms), open('heldout.json', 'w'), indent=1)
