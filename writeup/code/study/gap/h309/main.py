"""h309 main: R(M), the off-diagonal excess OD, its M-dependence, and its decomposition by d."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pl import xlevel

TWO_PI = 2.0 * math.pi

def tm2(u, M):
    """|T_m|^2 for m=1..M."""
    ang = TWO_PI * np.mod(u, 1.0)
    out = np.empty(M + 1)
    out[0] = float(u.size) ** 2
    c = np.empty_like(ang); s = np.empty_like(ang)
    for m in range(1, M + 1):
        t = m * ang
        np.cos(t, out=c); np.sin(t, out=s)
        out[m] = c.sum() ** 2 + s.sum() ** 2
    return out

def DM(t, M):
    """sum_{m=1}^M cos(2 pi m t), t array."""
    d = np.mod(t, 1.0)
    s = np.sin(math.pi * d)
    with np.errstate(divide='ignore', invalid='ignore'):
        v = np.sin((2 * M + 1) * math.pi * d) / (2.0 * s) - 0.5
    v[np.abs(s) < 1e-12] = M
    return v

def by_d(Y, d, M, dmax=400):
    """OD contribution from pairs (x, x+delta), both narrow, for delta=1..dmax."""
    xv = d['xv']; nx = d['narrow_x']
    u = d['u']
    X = d['X']
    idx = np.full(int(xv[-1]) + 2, -1, dtype=np.int64)
    pos = np.arange(u.size)
    idx[xv.astype(np.int64)] = pos
    nn = nx
    out = []
    for delta in range(1, dmax + 1):
        a = pos[:-delta] if delta else pos
        b = pos[delta:]
        ok = nn[a] & nn[b]
        if not ok.any():
            out.append(0.0); continue
        t = u[b][ok] - u[a][ok]
        out.append(2.0 * float(DM(t, M).sum()))
    return out

def one(Y, M=2000, dmax=400, tag=''):
    d = xlevel(Y)
    u = d['u'][d['narrow_x']]
    n = u.size
    T2 = tm2(u, M)
    cum = np.cumsum(T2[1:])
    res = dict(tag=tag, Y=int(Y), X=int(d['X']), nN=int(n), npass=int(d['npass']),
               narrow=int(d['narrow_pass'].sum()))
    for MM in (125, 250, 500, 1000, 2000):
        if MM <= M:
            res['R_%d' % MM] = float(cum[MM - 1] / (MM * n))
            res['OD_%d' % MM] = float(cum[MM - 1] / (MM * n)) - 1.0
    for MM in (125, 250, 500, 1000):
        if 2 * MM <= M:
            s = float(cum[2 * MM - 1] - cum[MM - 1])
            res['Rdy_%d' % MM] = s / (MM * n)
    Ms = [m for m in (125, 250, 500, 1000, 2000) if m <= M]
    ys = [res['OD_%d' % m] for m in Ms]
    if all(v > 0 for v in ys):
        A = np.polyfit(np.log(Ms), np.log(ys), 1)
        res['a_OD'] = float(A[0])
    # decomposition by d at M
    cd = by_d(Y, d, M, dmax)
    tot_od = float(cum[M - 1]) - M * n
    res['OD_total_raw'] = tot_od
    res['cd_sum_20'] = float(sum(cd[:20]))
    res['cd_sum_dmax'] = float(sum(cd))
    res['frac_d20'] = float(sum(cd[:20]) / tot_od) if tot_od else float('nan')
    res['frac_dmax'] = float(sum(cd) / tot_od) if tot_od else float('nan')
    res['cd_head'] = [float(v / tot_od) for v in cd[:8]] if tot_od else []
    return res, cd

if __name__ == '__main__':
    out = []
    for Y in (10**8, 10**9, 10**10):
        r, cd = one(Y, M=2000, dmax=400, tag='main')
        print({k: (round(v, 5) if isinstance(v, float) else v)
               for k, v in r.items() if k != 'cd_head'})
        print('   cd_head', [round(v, 5) for v in r['cd_head']])
        out.append(r)
    json.dump(out, open('main.json', 'w'), indent=1)
