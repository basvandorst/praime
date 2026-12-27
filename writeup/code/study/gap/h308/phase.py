import sys, math
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h308')
from harm import *
import numpy as np

Y = 10**10
d = xlevel(Y); uniq, inv, nar, cnt, xc, npass = narrow_mask(d)
keep = nar[inv]; pid = inv[keep]
xs = d['xs'][keep].astype(np.float64); uu = d['u'][keep]
kk = (uniq // 10**12).astype(np.int64); nn = ((uniq // 10**6) % 10**6).astype(np.int64)
jj = (uniq % 10**6).astype(np.int64)
npid = np.unique(pid)
# For each narrow passage: is u_x linear in x with slope -j/k, and what is the intercept?
rows = []
for p in npid[:400]:
    sel = pid == p
    if sel.sum() < 20: continue
    k = int(kk[p]); j = int(jj[p]); n = int(nn[p])
    X = xs[sel]; U = uu[sel]
    C = np.mod(U + (j / k) * X, 1.0)          # intercept if slope is exactly -j/k
    Cu = np.unwrap(C * 2 * np.pi) / (2 * np.pi)
    L = n + j / k
    rows.append((k, j, n, float(np.std(Cu)), float(np.median(Cu)),
                 math.fmod(2.0 * math.sqrt(Y * L), 1.0), math.fmod(math.sqrt(Y * L), 1.0)))
A = np.array([r[3] for r in rows])
print('passages examined: %d' % len(rows))
print('slope -j/k correct?  sd of the implied intercept within a passage:')
print('   median %.5f   90th pct %.5f   max %.5f   (0 = exactly linear)'
      % (np.median(A), np.percentile(A, 90), A.max()))
# compare measured intercept with the two candidate closed forms
mC = np.array([math.fmod(r[4], 1.0) % 1.0 for r in rows])
c2 = np.array([r[5] % 1.0 for r in rows]); c1 = np.array([r[6] % 1.0 for r in rows])
def circdist(a, b):
    dd = np.abs(np.mod(a - b + 0.5, 1.0) - 0.5); return dd
print()
print('circular distance from the measured intercept (0 = perfect, 0.25 = random):')
print('   to 2*sqrt(Y L) mod 1 : median %.4f' % np.median(circdist(mC, c2)))
print('   to   sqrt(Y L) mod 1 : median %.4f' % np.median(circdist(mC, c1)))
print('   to a random phase    : median %.4f' % np.median(circdist(mC, np.random.default_rng(1).random(len(mC)))))
