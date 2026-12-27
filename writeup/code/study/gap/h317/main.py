"""P1-P5: exponent, M-independence, tolerance law, alpha^2 scaling, the first piece."""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import core

def grid(H):
    g, h = [], 1
    while h <= H:
        g.append(h); h = max(h + 1, int(h * 1.3))
    if g[-1] != H: g.append(H)
    return g

def hmin_eps(part, d, g, eps):
    ok = [abs(part[h - 1] - d) < eps for h in g]
    for i in range(len(g)):
        if all(ok[i:]): return g[i]
    return None

def analyse(Y, x0, Ms=(8, 16, 32, 64), epss=(0.5, 1.0, 2.0)):
    L = core.ell(Y, x0)
    if L < 24: return None
    r, D = core.residues(Y, x0, L)
    H = int(4 * L); g = grid(H)
    ab, im = core.harmonics(r, D, H)
    out = dict(x0=x0, l=L, H=H)
    # alpha from the default-M range, and from a fixed band of m, both reported
    Md = core.mdefault(L)
    out['alpha'] = float(np.median(ab[1:Md + 1])) / math.sqrt(L)
    out['alpha_fix'] = float(np.median(ab[1:65])) / math.sqrt(L)
    # default-M H_min (for P1/P4)
    sp, sm = core.sets(r, D, Md)
    dd = sp - sm
    pd = core.partials(im, Md, H)
    h = hmin_eps(pd, dd, g, 0.5)
    out['M_def'] = Md; out['delta_def'] = dd; out['S_def'] = sp + sm
    out['hmin_def'] = h
    # P2: fixed M sweep
    hm = {}
    for M in Ms:
        if M > L // 4: continue
        sp, sm = core.sets(r, D, M)
        if sp + sm == 0: continue
        d = sp - sm
        p = core.partials(im, M, H)
        hh = hmin_eps(p, d, g, 0.5)
        if hh is not None: hm[M] = dict(h=hh, delta=d, S=sp + sm)
    out['sweepM'] = hm
    # P3: tolerance, at default M
    te = {}
    for e in epss:
        hh = hmin_eps(pd, dd, g, e)
        if hh is not None: te[str(e)] = hh
    out['tol'] = te
    return out

def band(Y, n=16):
    A = int(math.isqrt(Y)); res = []
    for i in range(n):
        x0 = int(round(A * (2.0 ** (i / float(n)))))
        a = analyse(Y, x0)
        if a: res.append(a)
    return res

if __name__ == '__main__':
    Ys = [int(a) for a in sys.argv[1:]] or [10**6, 10**7, 10**8]
    allr = {}
    for Y in Ys:
        rs = band(Y)
        fp = analyse(Y, int(math.isqrt(Y)))          # the first piece
        med = lambda f, s=rs: float(np.median([f(r) for r in s]))
        hs = [r for r in rs if r['hmin_def']]
        rat = [max(v['h'] for v in r['sweepM'].values()) / min(v['h'] for v in r['sweepM'].values())
               for r in rs if len(r['sweepM']) >= 2]
        tol = [r['tol']['0.5'] / r['tol']['2.0'] for r in rs
               if '0.5' in r['tol'] and '2.0' in r['tol']]
        ab = med(lambda r: r['alpha'])
        d = dict(n=len(rs), l_med=med(lambda r: r['l']),
                 hmin_over_l=float(np.median([r['hmin_def'] / r['l'] for r in hs])),
                 hmin_med=float(np.median([r['hmin_def'] for r in hs])),
                 alpha=ab, alpha_fix=med(lambda r: r['alpha_fix']),
                 nsweep=len(rat), ratM=float(np.median(rat)) if rat else None,
                 ratM_max=float(max(rat)) if rat else None,
                 ntol=len(tol), ratTol=float(np.median(tol)) if tol else None,
                 fp_alpha=fp['alpha'] if fp else None,
                 fp_hmin_over_l=(fp['hmin_def'] / fp['l']) if fp and fp['hmin_def'] else None,
                 fp_l=fp['l'] if fp else None,
                 pooled=[(r['hmin_def'] / r['l'], r['alpha']) for r in hs])
        d['fp_alpha_ratio'] = (d['fp_alpha'] / ab) if d['fp_alpha'] else None
        allr[str(Y)] = d
        print(Y, json.dumps({k: v for k, v in d.items() if k != 'pooled'}))
    json.dump(allr, open(os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                     'main_%s.json' % '_'.join(str(y) for y in Ys)), 'w'), indent=1)
