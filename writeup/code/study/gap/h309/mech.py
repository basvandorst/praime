"""Where the off-diagonal excess lives: the c_d profile, and whether d tracks beta's convergents."""
import sys, os, json, math
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from pl import xlevel
from main import DM, tm2

def profile(Y, M=2000, dmax=400):
    d = xlevel(Y)
    u = d['u']; nx = d['narrow_x']; pos = np.arange(u.size)
    un = u[nx]; n = un.size
    T2 = tm2(un, M); tot = float(T2[1:].sum()) - M * n
    cd = np.zeros(dmax + 1)
    clo = np.zeros(dmax + 1)   # fraction of x with ||du|| < 1/M, per d
    for delta in range(1, dmax + 1):
        a = pos[:-delta]; b = pos[delta:]
        ok = nx[a] & nx[b]
        if not ok.any():
            continue
        t = np.mod(u[b][ok] - u[a][ok], 1.0)
        cd[delta] = 2.0 * float(DM(t, M).sum())
        tt = np.minimum(t, 1.0 - t)
        clo[delta] = float((tt < 1.0 / M).mean())
    order = np.argsort(-np.abs(cd))
    frac = cd / tot
    cum = np.cumsum(np.sort(-np.abs(frac)))  # how fast |c_d| accumulates
    top = [(int(k), round(float(frac[k]), 4), round(float(clo[k]), 5)) for k in order[:12]]
    return dict(Y=int(Y), nN=int(n), tot=tot, M=M,
                top12=top, base_clo=2.0 / M,
                frac_d20=float(frac[1:21].sum()), frac_d100=float(frac[1:101].sum()),
                frac_dmax=float(frac[1:].sum()),
                n_d_half=int(np.searchsorted(cum, 0.5 * np.abs(frac[1:]).sum()) + 1),
                clo_max=float(clo.max()), clo_med=float(np.median(clo[1:])),
                cd=[float(v) for v in cd]), d

def trim(Y, M=1000):
    """P8: remove the long passages (|f''| l^2 > 1 at m=1) and recompute OD."""
    d = xlevel(Y)
    xc = d['xc']; cnt = d['cnt']
    f2 = 2.0 * Y / xc ** 3
    long_p = (f2 * cnt ** 2) > 1.0
    keep_p = d['narrow_pass'] & (~long_p)
    un = d['u'][d['narrow_x']]
    uk = d['u'][keep_p[d['inv']]]
    def OD(u):
        n = u.size
        return float(tm2(u, M)[1:].sum() / (M * n)) - 1.0, n
    of, nf = OD(un); ot, nt = OD(uk)
    return dict(Y=int(Y), M=M, n_long=int((long_p & d['narrow_pass']).sum()),
                n_narrow=int(d['narrow_pass'].sum()),
                frac_pass_long=float((long_p & d['narrow_pass']).sum() / d['narrow_pass'].sum()),
                frac_x_long=float(1 - nt / nf),
                OD_full=of, OD_trim=ot, ratio=ot / of if of else float('nan'))

if __name__ == '__main__':
    res = {'profile': [], 'trim': []}
    for Y in (10**8, 10**9, 10**10):
        p, _ = profile(Y, M=2000, dmax=400)
        print('Y=%.0e nN=%d  frac d<=20 %.4f  d<=100 %.4f  d<=400 %.4f  |c_d| half in %d values'
              % (Y, p['nN'], p['frac_d20'], p['frac_d100'], p['frac_dmax'], p['n_d_half']))
        print('   clo: median %.5f  max %.5f  vs equidistribution %.5f'
              % (p['clo_med'], p['clo_max'], p['base_clo']))
        print('   top (d, c_d/OD, clo):', p['top12'][:8])
        res['profile'].append(p)
    for Y in (10**8, 10**9, 10**10):
        t = trim(Y, M=1000)
        print('TRIM Y=%.0e  long passages %d/%d (%.3f), x removed %.3f  OD %.4f -> %.4f  ratio %.3f'
              % (Y, t['n_long'], t['n_narrow'], t['frac_pass_long'], t['frac_x_long'],
                 t['OD_full'], t['OD_trim'], t['ratio']))
        res['trim'].append(t)
    json.dump(res, open('mech.json', 'w'), indent=1)
