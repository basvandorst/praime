"""Same- vs different-passage split; P9 structured Y; held-out Y."""
import sys, os, json, math, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pl import xlevel
from main import DM, tm2

SEED = 309_27122026

def split(Y, M=2000, dmax=400):
    d = xlevel(Y)
    u = d['u']; nx = d['narrow_x']; pos = np.arange(u.size); inv = d['inv']
    cd_s = np.zeros(dmax + 1); cd_o = np.zeros(dmax + 1); cd = np.zeros(dmax + 1)
    for delta in range(1, dmax + 1):
        a = pos[:-delta]; b = pos[delta:]
        ok = nx[a] & nx[b]
        if not ok.any():
            continue
        t = np.mod(u[b][ok] - u[a][ok], 1.0)
        v = DM(t, M)
        same = inv[a][ok] == inv[b][ok]
        cd[delta] = 2.0 * float(v.sum())
        cd_s[delta] = 2.0 * float(v[same].sum())
        cd_o[delta] = 2.0 * float(v[~same].sum())
    un = u[nx]; n = un.size
    tot = float(tm2(un, M)[1:].sum()) - M * n
    ell = float(d['cnt'][d['narrow_pass']].mean())
    topd = int(np.argmax(cd))
    return dict(Y=int(Y), nN=int(n), tot=tot, ell=ell, top_d=topd, top_d_over_ell=topd / ell,
                K0=1.1447 * Y ** (1 / 6),
                same=float(cd_s[1:].sum() / tot), other=float(cd_o[1:].sum() / tot),
                OD=tot / (M * n))

def quick(Y, M=1000):
    d = xlevel(Y)
    un = d['u'][d['narrow_x']]; n = un.size
    T2 = tm2(un, M); cum = np.cumsum(T2[1:])
    v = np.sort(np.mod(un, 1.0)); ext = np.concatenate([v, v + 1.0])
    r = np.searchsorted(ext, v + 1.0 / M, side='right') - np.arange(1, n + 1)
    npc = int(2 * r.sum())
    ods = {}
    for MM in (125, 250, 500, 1000):
        ods[MM] = float(cum[MM - 1] / (MM * n)) - 1.0
    Ms = sorted(ods); ys = [ods[m] for m in Ms]
    a = float(np.polyfit(np.log(Ms), np.log(ys), 1)[0]) if all(y > 0 for y in ys) else float('nan')
    return dict(Y=int(Y), nN=int(n), c_over_X=float((Y - math.isqrt(Y) ** 2) / math.isqrt(Y)),
                R_1000=float(cum[999] / (1000 * n)),
                Rdy_500=float((cum[999] - cum[499]) / (500 * n)),
                OD=ods, a_OD=a, Q3=npc * M / (2.0 * n * n))

if __name__ == '__main__':
    out = {'split': [], 'structured': [], 'heldout': None}
    for Y in (10**8, 10**9, 10**10):
        s = split(Y)
        print('SPLIT Y=%.0e  ell=%.1f K0=%.1f  top d=%d (d/ell=%.3f)  same-passage %.3f  cross %.3f'
              % (Y, s['ell'], s['K0'], s['top_d'], s['top_d_over_ell'], s['same'], s['other']))
        out['split'].append(s)
    rnd = random.Random(SEED)
    sq = 31623 ** 2
    tests = [('perfect square', sq), ('square+1', sq + 1),
             ('highly composite', 963761198400 % 10**10 + 10**9)]
    for _ in range(3):
        tests.append(('random', rnd.randrange(10**9, 10**10)))
    for tag, Y in tests:
        q = quick(Y)
        print('P9 %-17s Y=%d  c/X=%.3f  R_1000=%.3f  Rdy_500=%.3f  Q3=%.3f'
              % (tag, Y, q['c_over_X'], q['R_1000'], q['Rdy_500'], q['Q3']))
        q['tag'] = tag; out['structured'].append(q)
    Yh = rnd.randrange(10**12, 10**13)
    h = quick(Yh)
    print('HELD OUT Y=%d  c/X=%.3f  nN=%d  R_1000=%.4f  Rdy_500=%.4f  OD=%s  a=%.3f  Q3=%.4f'
          % (Yh, h['c_over_X'], h['nN'], h['R_1000'], h['Rdy_500'],
             {k: round(v, 3) for k, v in h['OD'].items()}, h['a_OD'], h['Q3']))
    s = split(Yh, M=1000, dmax=400)
    print('HELD OUT split: ell=%.1f top d=%d (d/ell=%.3f) same %.3f cross %.3f'
          % (s['ell'], s['top_d'], s['top_d_over_ell'], s['same'], s['other']))
    h['split'] = s; out['heldout'] = h
    json.dump(out, open('fin.json', 'w'), indent=1)
