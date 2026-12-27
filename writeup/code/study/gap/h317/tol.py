"""The tolerance law H_min ~ eps^-2 (the 'rule creates the hardness' rate), and the M-slope spread."""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, core
from main import grid, hmin_eps

EPS = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0)

def run(Y, n=14):
    A = int(math.isqrt(Y)); rows = []
    for i in range(n):
        x0 = int(round(A * (2.0 ** (i / float(n)))))
        L = core.ell(Y, x0)
        if L < 200: continue
        r, D = core.residues(Y, x0, L)
        H = int(6 * L); g = grid(H)
        ab, im = core.harmonics(r, D, H)
        M = core.mdefault(L)
        sp, sm = core.sets(r, D, M)
        d = sp - sm
        p = core.partials(im, M, H)
        hh = {e: hmin_eps(p, d, g, e) for e in EPS}
        if any(v is None for v in hh.values()): continue
        xs = [(math.log(e), math.log(hh[e])) for e in EPS]
        mx = sum(a for a, _ in xs) / len(xs); my = sum(b for _, b in xs) / len(xs)
        num = sum((a - mx) * (b - my) for a, b in xs); den = sum((a - mx) ** 2 for a, _ in xs)
        rows.append(dict(x0=x0, l=L, slope=num / den,
                         h={str(e): hh[e] for e in EPS},
                         alpha=float(np.median(ab[1:65])) / math.sqrt(L)))
    return rows

if __name__ == '__main__':
    Ys = [int(a) for a in sys.argv[1:]] or [10**7, 10**8]
    out = {}
    for Y in Ys:
        rows = run(Y)
        sl = [r['slope'] for r in rows]
        out[str(Y)] = dict(n=len(rows), slope_med=float(np.median(sl)),
                           slope_mean=float(np.mean(sl)), slope_sd=float(np.std(sl, ddof=1)),
                           slope_se=float(np.std(sl, ddof=1) / math.sqrt(len(sl))),
                           slopes=[round(s, 3) for s in sl],
                           byeps={str(e): float(np.median([r['h'][str(e)] / r['l'] for r in rows]))
                                  for e in EPS})
        print(Y, 'n=%d  slope in eps: med %.3f mean %.3f +- %.3f (se)' %
              (len(rows), out[str(Y)]['slope_med'], out[str(Y)]['slope_mean'], out[str(Y)]['slope_se']))
        print('   H_min/l by eps:', {k: round(v, 3) for k, v in out[str(Y)]['byeps'].items()})
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'tol.json'), 'w'), indent=1)
