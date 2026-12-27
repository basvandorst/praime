"""P6 (block quantifier), P7 (Y quantifier), and the unregistered m* breakdown scaling."""
import sys, os, json, math, random
import numpy as np
_D = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _D)
from xlevel import xlevel

SEED = 4410271


def harm(Y, Xf=1.0, Xhi=2.0, mmax=600):
    d = xlevel(Y, Xf, Xhi)
    uu = d['u'][d['narrow_x']]
    out = np.empty(mmax + 1)
    for m in range(1, mmax + 1):
        ph = 2 * np.pi * m * uu
        out[m] = math.hypot(np.cos(ph).sum(), np.sin(ph).sum())
    return d, out


def mstar(d, uu_unused, mmax=120):
    """Largest m for which the geometric (linear-in-x) model tracks the true passage sums
    to within 15 % in aggregate. Measures where K's own weight stops representing the truth."""
    inv = d['inv']; u = d['u']
    order = np.argsort(inv, kind='stable')
    inv_s = inv[order]; u_s = u[order]
    bounds = np.searchsorted(inv_s, np.arange(d['npass'] + 1))
    segs = []
    for p in range(d['npass']):
        if not d['narrow_pass'][p]:
            continue
        a, b = bounds[p], bounds[p + 1]
        if b - a < 4:
            continue
        up = u_s[a:b]
        du = np.diff(up); du = du - np.round(du)
        segs.append((up, float(np.median(du)), b - a))
    best = 0
    for m in range(1, mmax + 1):
        tt = gg = 0.0
        for up, s, L in segs:
            ph = 2 * np.pi * m * up
            tt += math.hypot(np.cos(ph).sum(), np.sin(ph).sum())
            t = m * s; t -= round(t)
            gg += min(L, L if abs(t) < 1e-12 else
                      abs(math.sin(math.pi * m * s * L) / math.sin(math.pi * m * s)))
        if abs(tt / gg - 1.0) <= 0.15:
            best = m
        else:
            break
    return best


if __name__ == '__main__':
    res = {}
    # P6: blocks at one Y
    Y = 11254105860
    rows = []
    for Xf in (1.0, 1.3, 1.6):
        d, Tm = harm(Y, Xf, 2.0)
        r = dict(Xf=Xf, nN=int(d['nN']), T1=float(Tm[1]),
                 med=float(np.median(Tm[200:601])), sqrt_nN=math.sqrt(d['nN']),
                 T1_over_Y13=float(Tm[1]) / Y ** (1 / 3),
                 med_over_sqrtnN=float(np.median(Tm[200:601])) / math.sqrt(d['nN']))
        rows.append(r); print('P6 Xf=%.1f' % Xf, json.dumps(r), flush=True)
    res['P6'] = rows
    t1s = [r['T1_over_Y13'] for r in rows]
    res['P6_factor'] = max(t1s) / min(t1s)
    print('P6 factor (max/min of T1/Y^(1/3)) = %.2f' % res['P6_factor'])

    # P7: special Y against random Y at 1e10
    pyrng = random.Random(SEED)
    specials = [('square', 105409**2), ('square+1', 105409**2 + 1),
                ('highly_composite', 2**4 * 3**3 * 5**2 * 7 * 11 * 13 * 17 * 19 * 23)]
    rows = []
    for tag, Yv in specials:
        d, Tm = harm(Yv, 1.0, 2.0)
        rows.append(dict(tag=tag, Y=int(Yv), nN=int(d['nN']), T1=float(Tm[1]),
                         T1_over_Y13=float(Tm[1]) / Yv ** (1 / 3),
                         med=float(np.median(Tm[200:601])),
                         med_over_sqrtnN=float(np.median(Tm[200:601])) / math.sqrt(d['nN'])))
        print('P7', tag, json.dumps(rows[-1]), flush=True)
    rnd = []
    for _ in range(6):
        Yv = pyrng.randrange(10**10, int(1.2 * 10**10))
        d, Tm = harm(Yv, 1.0, 2.0)
        rnd.append(dict(Y=int(Yv), T1_over_Y13=float(Tm[1]) / Yv ** (1 / 3),
                        med_over_sqrtnN=float(np.median(Tm[200:601])) / math.sqrt(d['nN'])))
        print('P7 random', json.dumps(rnd[-1]), flush=True)
    res['P7_special'] = rows; res['P7_random'] = rnd
    medr = float(np.median([r['T1_over_Y13'] for r in rnd]))
    res['P7_median_random_T1'] = medr
    res['P7_ratios'] = {r['tag']: r['T1_over_Y13'] / medr for r in rows}
    print('P7 ratios to random median:', json.dumps(res['P7_ratios']))

    # unregistered: m* scaling
    ms = []
    for Yv in (10**8, 10**9, 10**10):
        d, _ = harm(Yv, 1.0, 2.0, mmax=4)
        v = mstar(d, None)
        ms.append(dict(Y=Yv, mstar=v, Y16=Yv ** (1 / 6)))
        print('m* at Y=%d : %d   (Y^(1/6)=%.1f)' % (Yv, v, Yv ** (1 / 6)), flush=True)
    res['mstar'] = ms
    json.dump(res, open('blocks.json', 'w'), indent=1)
