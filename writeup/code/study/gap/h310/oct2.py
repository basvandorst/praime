import sys, json, math
import numpy as np
sys.path.insert(0, '.')
from narrow import narrow_u
from oct import absT2

Y = int(sys.argv[1]); tag = sys.argv[2]; mode = sys.argv[3]
nsamp = int(sys.argv[4]) if len(sys.argv) > 4 else 128
d = narrow_u(Y); u = d['u']; N = len(u)
rng = np.random.default_rng(310)
if mode == 'cum':
    tot = sum(absT2(u, m) for m in range(1, 2001))
    R = tot / (2000 * N)
    print('Y=%d |N|=%d R_cum(2000)=%.4f' % (Y, N, R))
    json.dump(dict(Y=Y, N=N, R_cum_2000=R), open('cum_%s.json' % tag, 'w'))
else:
    J = int(math.ceil(math.log2(8 * N)))
    rows = []
    print('Y=%d |N|=%d' % (Y, N))
    print(' %-9s %-5s %-8s %-8s %s' % ('M', 'n', 'R_oct', 'Rmax', 'M/|N|'))
    for e in range(1, J + 1):
        M = 2 ** e; lo, hi = M // 2 + 1, M; L = hi - lo + 1
        ms = np.arange(lo, hi + 1) if L <= nsamp else np.unique(rng.integers(lo, hi + 1, nsamp))
        v = np.array([absT2(u, int(m)) for m in ms]) / N
        rows.append(dict(M=M, n=int(len(ms)), R=float(v.mean()), Rmax=float(v.max()), MoverN=M / N))
        print(' %-9d %-5d %-8.4f %-8.2f %.4g' % (M, len(ms), v.mean(), v.max(), M / N))
    json.dump(dict(Y=Y, N=N, octaves=rows), open('oct_%s.json' % tag, 'w'))
