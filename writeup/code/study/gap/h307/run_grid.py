"""P6: does the recommended grid (random Y in a dyadic range) introduce a bias of its own?"""
import sys, random, json, statistics as st
from math import isqrt
sys.path.insert(0, '.')
from grid import piece
from run_gap import interior_baseline

random.seed(20261227)
# (a) distribution of c/x0 for random Y in a dyadic range
N = 2000
vals = sorted((lambda Y: (Y - isqrt(Y)**2)/isqrt(Y))(random.randrange(10**12, 2*10**12)) for _ in range(N))
maxdev = max(max(abs((i+1)/N - v/2.0), abs(i/N - v/2.0)) for i, v in enumerate(vals))
print('(a) c/x0 vs uniform[0,2): max deviation = %.4f over %d draws (registered < 0.05)' % (maxdev, N))
print('    median c/x0 = %.4f (uniform would give 1.0000)' % st.median(vals))
frac_exposed = sum(1 for v in vals if min(abs(v - k) for k in (0,1,2)) < 1/13.0) / N
print('    fraction landing in the exposed family g < x0/M (approx, thr/x0 ~ 1/M ~ 1/13): %.3f' % frac_exposed)

# (b) does a bulk statistic differ between the two grids?
print()
pot = [10**12, 10**13, 10**14]
rnd = [random.randrange(10**12, 10**14) for _ in range(6)]
bp = [interior_baseline(Y, npieces=8, seed=5) for Y in pot]
br = [interior_baseline(Y, npieces=8, seed=5) for Y in rnd]
# normalise by the predicted 2/M so the comparison is scale-free
def norm(Y, b):
    x0, c, l, M = piece(Y); return b * M / 2.0
np_, nr = [norm(Y,b) for Y,b in zip(pot,bp)], [norm(Y,b) for Y,b in zip(rnd,br)]
print('(b) interior |S_-|/l normalised by 2/M:')
print('    powers of ten : %s  median %.4f' % (['%.4f'%v for v in np_], st.median(np_)))
print('    random Y      : %s  median %.4f' % (['%.4f'%v for v in nr], st.median(nr)))
d = abs(st.median(np_) - st.median(nr)) / st.median(nr)
print('    relative disagreement %.3f (registered < 0.10): %s' % (d, 'HOLDS' if d < 0.10 else 'FAILS'))
json.dump({'maxdev': maxdev, 'median_c_x0': st.median(vals), 'frac_exposed': frac_exposed,
           'pot': np_, 'rnd': nr, 'reldiff': d}, open('grid_check.json', 'w'), indent=1)
