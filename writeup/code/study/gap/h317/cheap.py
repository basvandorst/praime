"""P6 / directive item 3: do 335's forced interval and 338's wrap classes resolve a window at all?"""
import json, math, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, core

def gval(rt, D, M):
    if M * rt < D: return -1
    if M * (D - rt) < D: return +1
    return 0

def forced(Y):
    x0 = int(math.isqrt(Y)); c = Y - x0 * x0
    L = core.ell(Y, x0); M = core.mdefault(L)
    r, D = core.residues(Y, x0, L)
    T = int(math.isqrt(max(0, x0 // M)))          # 334/335: t^2 < x0/M
    T = min(T, L - 1)
    g = [gval(int(r[t]), D, M) for t in range(L)]
    inside = [g[t] for t in range(0, T + 1)]
    # a generic sub-range of the same length, far from the start
    a = max(T + 1, L // 2); b = min(L, a + len(inside))
    outside = g[a:b]
    def cross(v): return sum(1 for i in range(1, len(v)) if v[i] != v[i - 1])
    return dict(Y=Y, x0=x0, c=c, l=L, M=M, T=T,
                n_inside=len(inside), frac_minus=float(np.mean([x == -1 for x in inside])),
                crossings_inside=cross(inside), crossings_outside=cross(outside),
                n_outside=len(outside),
                frac_zero_outside=float(np.mean([x == 0 for x in outside])) if outside else None,
                wrap_monotone=bool(all((int(r[t]) // (x0 * x0)) <= (int(r[t + 1]) // (x0 * x0))
                                       for t in range(min(T, L - 2)))))

if __name__ == '__main__':
    out = []
    for Y in (10**6, 10**8, 10**10, 10**12):          # even powers of ten: c = 0 exactly
        out.append(forced(Y))
        print(json.dumps(out[-1]))
    for Y in (10**7, 10**9):                           # odd powers: c != 0
        out.append(forced(Y))
        print(json.dumps(out[-1]))
    json.dump(out, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'cheap.json'), 'w'), indent=1)
