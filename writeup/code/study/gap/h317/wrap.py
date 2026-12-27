"""UNREGISTERED (flagged as such): does 338's wrap-class decomposition resolve the 1/M window
below Theta(l) per piece?  w(t) = floor((t^2+c)/x0); on each class r_t should be polynomial."""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, core

def study(Y, x0):
    c = Y - x0 * x0 if x0 == int(math.isqrt(Y)) else None
    L = core.ell(Y, x0); M = core.mdefault(L)
    r, D = core.residues(Y, x0, L)
    # general c for an arbitrary band piece: Y = x0^2 + c only at the first piece, so use
    # the generic wrap variable of 338 applied to THIS piece's residue sequence.
    cc = Y - x0 * x0
    w = [(t * t + cc) // x0 for t in range(L)]
    mono = all(w[i] <= w[i + 1] for i in range(L - 1))
    nclass = len(set(w))
    # is r_t the polynomial s*x0^2 - c*x0*t + c*t^2 (mod D) with s = (t^2+c) mod x0 ?
    bad = 0
    for t in range(L):
        s = (t * t + cc) % x0
        pred = (s * x0 * x0 - cc * x0 * t + cc * t * t) % D
        if pred != int(r[t]): bad += 1
    # g-constant runs inside each wrap class
    def gv(rt):
        if M * rt < D: return -1
        if M * (D - rt) < D: return 1
        return 0
    g = [gv(int(r[t])) for t in range(L)]
    runs = 0; prev = None
    for t in range(L):
        if prev is None or w[t] != w[t - 1] or g[t] != g[t - 1]: runs += 1
        prev = t
    return dict(Y=Y, x0=x0, c=cc, l=L, M=M, nclass=nclass, monotone=mono,
                poly_exceptions=bad, runs=runs,
                runs_per_class=runs / float(nclass),
                nclass_over_l=nclass / float(L),
                pred_l2_over_x0=(L * L) / float(x0),
                S=int(sum(1 for v in g if v != 0)), delta=int(sum(g)))

if __name__ == '__main__':
    out = []
    for Y in (10**8, 10**10, 10**12):
        A = int(math.isqrt(Y))
        for x0 in (A, int(A * 1.4), 2 * A):
            out.append(study(Y, x0))
            o = out[-1]
            print('Y=1e%-2d x0/A=%.2f l=%-6d nclass=%-6d (l^2/x0=%.1f) nclass/l=%.4f '
                  'runs/class=%.3f polyexc=%d mono=%s'
                  % (len(str(Y)) - 1, x0 / A, o['l'], o['nclass'], o['pred_l2_over_x0'],
                     o['nclass_over_l'], o['runs_per_class'], o['poly_exceptions'], o['monotone']))
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'wrap.json'), 'w'), indent=1)
