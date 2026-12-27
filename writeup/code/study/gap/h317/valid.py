"""Reproduce the published figures of sections 316 and 360 from this implementation."""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import core

def grid_of(L, cap_mult=4):
    H = int(cap_mult * L)
    g, h = [], 1
    while h <= H:
        g.append(h); h = max(h + 1, int(h * 1.3))
    if g[-1] != H: g.append(H)
    return g, H

def piece(Y, x0, Mfac=None):
    L = core.ell(Y, x0)
    if L < 24: return None
    r, D = core.residues(Y, x0, L)
    M = core.mdefault(L) if Mfac is None else Mfac
    sp, sm = core.sets(r, D, M)
    S = sp + sm
    if S == 0: return None
    d = sp - sm
    g, H = grid_of(L)
    ab, im = core.harmonics(r, D, H)
    part = core.partials(im, M, H)
    hm = core.hmin(part, d, g)
    nint = int((r == 0).sum())
    return dict(x0=x0, l=L, M=M, S=S, delta=d, nint=nint,
                absU_med=float(np.median(ab[1:M + 1])) / math.sqrt(L),
                absU_lo=float(np.median(ab[1:M // 2 + 1])),
                absU_hi=float(np.median(ab[M // 2 + 1:M + 1])),
                inter=int(sp + sm - S), hmin=hm, H=H,
                err_at_H=float(abs(part[-1] - d)))

def run(Y, n=16):
    A = int(math.isqrt(Y)); out = []
    for i in range(n):
        x0 = int(round(A * (2.0 ** (i / float(n)))))
        p = piece(Y, x0)
        if p: out.append(p)
    return out

if __name__ == '__main__':
    res = {}
    for Y in (10**6, 10**7, 10**8):
        rs = run(Y)
        med = lambda k: float(np.median([r[k] for r in rs]))
        hm = [r for r in rs if r['hmin'] is not None]
        res[str(Y)] = dict(
            n=len(rs), l_med=med('l'),
            absU=med('absU_med'),
            hilo=float(np.median([r['absU_hi'] / r['absU_lo'] for r in rs])),
            dOverSqrtS=float(np.median([abs(r['delta']) / math.sqrt(r['S']) for r in rs])),
            SoverL=float(np.median([r['S'] / r['l'] for r in rs])),
            SoverPred=float(np.median([(r['S'] / r['l']) / (1.0 / (2 * math.sqrt(r['l']))) for r in rs])),
            hmin_over_l=float(np.median([r['hmin'] / r['l'] for r in hm])) if hm else None,
            n_hmin=len(hm), inter=sum(r['inter'] for r in rs),
            err_med=float(np.median([r['err_at_H'] for r in rs])))
        print(Y, json.dumps(res[str(Y)]))
    json.dump(res, open('valid.json', 'w'), indent=1)
