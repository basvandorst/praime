"""P2 follow-up: how does H_min actually scale with the window width 1/M?"""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, core
from main import grid, hmin_eps

def sweep(Y, n=14, Ms=(4, 8, 16, 32, 64, 128)):
    A = int(math.isqrt(Y)); rows = []
    for i in range(n):
        x0 = int(round(A * (2.0 ** (i / float(n)))))
        L = core.ell(Y, x0)
        if L < 300: continue
        r, D = core.residues(Y, x0, L)
        H = int(6 * L); g = grid(H)
        ab, im = core.harmonics(r, D, H)
        alpha = float(np.median(ab[1:65])) / math.sqrt(L)
        row = dict(x0=x0, l=L, alpha=alpha, h={}, S={}, d={})
        for M in Ms:
            sp, sm = core.sets(r, D, M)
            if sp + sm == 0: continue
            d = sp - sm
            p = core.partials(im, M, H)
            hh = hmin_eps(p, d, g, 0.5)
            row['h'][M] = hh; row['S'][M] = sp + sm; row['d'][M] = d
        rows.append(row)
    return rows

if __name__ == '__main__':
    Ys = [int(a) for a in sys.argv[1:]] or [10**7, 10**8]
    out = {}
    for Y in Ys:
        rows = sweep(Y)
        Ms = sorted({M for r in rows for M in r['h'] if r['h'][M] is not None})
        tab = {}
        for M in Ms:
            v = [r['h'][M] / r['l'] for r in rows if r['h'].get(M)]
            nn = sum(1 for r in rows if M in r['h'] and r['h'][M] is None)
            tab[M] = dict(n=len(v), nonsettle=nn,
                          med=float(np.median(v)) if v else None,
                          medS=float(np.median([r['S'][M] for r in rows if M in r['S']])),
                          medD=float(np.median([abs(r['d'][M]) for r in rows if M in r['d']])))
        # OLS of log H_min on log M, per piece, then median slope
        sl = []
        for r in rows:
            xs = [(math.log(M), math.log(r['h'][M])) for M in Ms if r['h'].get(M)]
            if len(xs) >= 4:
                mx = sum(a for a, _ in xs) / len(xs); my = sum(b for _, b in xs) / len(xs)
                num = sum((a - mx) * (b - my) for a, b in xs); den = sum((a - mx) ** 2 for a, _ in xs)
                sl.append(num / den)
        out[str(Y)] = dict(nrows=len(rows), l_med=float(np.median([r['l'] for r in rows])),
                           table={str(k): v for k, v in tab.items()},
                           slope_med=float(np.median(sl)) if sl else None,
                           slope_n=len(sl),
                           slopes=[round(s, 3) for s in sl])
        print(Y, 'l_med', out[str(Y)]['l_med'], 'slope in M:', out[str(Y)]['slope_med'])
        for M in Ms:
            t = tab[M]
            print('   M=%-4d H_min/l med %-8s |S| %-7.1f |D| %-5.1f  n=%d nonsettle=%d'
                  % (M, ('%.3f' % t['med']) if t['med'] else 'None', t['medS'], t['medD'], t['n'], t['nonsettle']))
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'width.json'), 'w'), indent=1)
