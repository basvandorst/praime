import sys, json, math
sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h308')
from harm import *
import numpy as np

rng = np.random.default_rng(20261227)
ms = np.arange(1, 2001)
i_hi = (ms >= 1000) & (ms <= 2000)
i_lo = (ms >= 200) & (ms <= 400)
res = {}

def run(Y, tag):
    d = xlevel(Y); uniq, inv, nar, cnt, xc, npass = narrow_mask(d)
    keep = nar[inv]; uu = d['u'][keep]; N = int(keep.sum())
    T = harmonics(uu, ms); aT = np.abs(T) / math.sqrt(N)
    # random-phase control with the same N
    ctrl = np.abs(np.exp(2j*np.pi*rng.random((400, N))).sum(axis=1)) / math.sqrt(N)
    W = float((np.abs(T) / (np.pi * ms)).sum())
    c = Y - math.isqrt(Y)**2
    r = dict(Y=int(Y), tag=tag, N=N, X=int(d['X']), c=int(c), c_over_X=c/d['X'],
             med_hi=float(np.median(aT[i_hi])), med_lo=float(np.median(aT[i_lo])),
             flat=float(np.median(aT[i_hi])/np.median(aT[i_lo])),
             T1=float(abs(T[0])), T1_rel=float(aT[0]),
             maxm=float(aT[3:].max()), max_over_sqrtlnM=float(aT[3:].max()/math.sqrt(math.log(2000))),
             ctrl_med=float(np.median(ctrl)), ctrl_rms=float(np.sqrt((ctrl**2).mean())),
             W=W, W_over_Y13=W/Y**(1/3))
    print('%-22s Y=%-17d c/X=%.2f N=%6d med_hi=%.4f flat=%.3f |T1|=%7.3f (rel %.5f) max=%.3f ctrl_med=%.4f W/Y^(1/3)=%.4f'
          % (tag, Y, r['c_over_X'], N, r['med_hi'], r['flat'], r['T1'], r['T1_rel'], r['maxm'], r['ctrl_med'], r['W_over_Y13']))
    return r, d, uniq, inv, nar

out = []
for scale, lab in ((10**9, '1e9'), (10**10, '1e10')):
    for i in range(3):
        Y = int(scale + rng.integers(1, scale // 10))
        r, *_ = run(Y, 'random-%s-%d' % (lab, i)); out.append(r)
# grid control: exact powers of ten (c = 0 at even powers)
for Y, lab in ((10**9, 'exact-1e9'), (10**10, 'exact-1e10')):
    r, d, uniq, inv, nar = run(Y, lab); out.append(r)
json.dump(out, open('/home/bas/praime/writeup/code/study/gap/h308/main.json', 'w'), indent=1)
