"""h302 main: the m-dependence of T_m = |sum_{x narrow} e(m u_x)|, and the k|m spike."""
import sys, os, json, math, random
import numpy as np
_D = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _D)
from xlevel import xlevel, T

SEED = 4410271
MMAX = 2000


def analyse(Y, Xf=1.0, Xhi=2.0, tag=''):
    d = xlevel(Y, Xf, Xhi)
    kn = np.unique(d['k'][d['narrow_pass']])
    Sk = set(int(v) for v in kn)
    nN = d['nN']
    uu = d['u'][d['narrow_x']]
    Tm = np.empty(MMAX + 1)
    for m in range(1, MMAX + 1):
        ph = 2.0 * np.pi * m * uu
        Tm[m] = math.hypot(np.cos(ph).sum(), np.sin(ph).sum())
    special = np.array([m for m in range(1, MMAX + 1)
                        if any(m % k == 0 for k in Sk)])
    generic = np.array([m for m in range(1, MMAX + 1)
                        if not any(m % k == 0 for k in Sk)])
    def med(idx):
        return float(np.median(Tm[idx])) if len(idx) else float('nan')
    pr = np.array([m for m in range(200, 2001)
                   if all(m % p for p in (2,3,5,7,11,13,17,19,23,29,31,37)) or m in (0,)])
    gen_lo = np.array([m for m in generic if 200 <= m <= 400])
    gen_hi = np.array([m for m in generic if 1000 <= m <= 2000])
    kk_as_m = np.array([k for k in sorted(Sk) if 1 <= k <= MMAX])
    W = float(sum(Tm[m] / (math.pi * m) for m in range(1, MMAX + 1)))
    out = dict(tag=tag, Y=int(Y), Xf=Xf, Xhi=Xhi, X=int(d['X']), nN=int(nN),
               npass=int(d['npass']), narrow_pass=int(d['narrow_pass'].sum()),
               k_narrow_min=int(kn.min()), k_narrow_max=int(kn.max()), n_knarrow=int(len(kn)),
               sqrt_nN=float(math.sqrt(nN)), Y13=float(Y ** (1 / 3)), Y14=float(Y ** 0.25),
               T1=float(Tm[1]), T2=float(Tm[2]),
               med_generic=med(generic), med_special=med(special),
               n_generic=int(len(generic)), n_special=int(len(special)),
               med_gen_lo=med(gen_lo), med_gen_hi=med(gen_hi),
               med_k_as_m=med(kk_as_m),
               max_T=float(Tm[1:].max()), argmax_T=int(Tm[1:].argmax() + 1),
               W=W, W_over_Y13=W / Y ** (1 / 3),
               Tm=[float(v) for v in Tm[1:]])
    out['P2_med_over_sqrtnN'] = out['med_gen_hi'] / out['sqrt_nN']
    out['P3_ratio'] = out['med_gen_hi'] / out['med_gen_lo']
    out['P4_SoverG'] = out['med_k_as_m'] / out['med_generic']
    out['P4_spec_over_gen'] = out['med_special'] / out['med_generic']
    return out


if __name__ == '__main__':
    pyrng = random.Random(SEED)
    res = {}
    for Yc, n, tag in ((10**9, 3, 'e9'), (10**10, 3, 'e10')):
        rows = []
        for i in range(n):
            Y = pyrng.randrange(Yc, int(1.2 * Yc))
            r = analyse(Y, 1.0, 2.0, '%s_r%d' % (tag, i))
            print(tag, i, 'Y=%d' % Y,
                  'T1=%.1f nN=%d sqrt=%.1f Y13=%.1f' % (r['T1'], r['nN'], r['sqrt_nN'], r['Y13']),
                  'P2=%.3f P3=%.3f P4=%.3f W/Y13=%.3f'
                  % (r['P2_med_over_sqrtnN'], r['P3_ratio'], r['P4_SoverG'], r['W_over_Y13']),
                  flush=True)
            rows.append(r)
        res[tag] = rows
    json.dump(res, open('main.json', 'w'))
    print('saved')
