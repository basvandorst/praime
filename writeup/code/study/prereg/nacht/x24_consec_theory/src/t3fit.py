import sys, json
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
from lsq import lstsq
for q in (3, 4, 5, 7, 8):
    S = load_soe(q, f"{W}/out/soe_q{q}_large.txt")
    f_ = phi(q); g = q / f_
    cells = sorted(next(iter(S.values())).keys())
    out = []
    for cell in cells:
        if cell[0] != cell[1] and cell > (cell[1], cell[0]): continue
        rows = []
        for L in sorted(S):
            lw = norm({k: v[0] + v[1] for k, v in S[L].items()}, q)[cell]
            soe = norm({k: v[0] + v[1] + v[2] for k, v in S[L].items()}, q)[cell]
            H = g / (-log(1 - g / L)); La = log(H)
            rows.append((La, H, H * H * (soe - lw)))
        X = [[r[0] ** 2, r[0], 1.0, r[0] ** 3 / r[1]] for r in rows]
        co, res = lstsq(X, [r[2] for r in rows])
        pred = 3 / 8 * (1 - f_ * (cell[0] == cell[1]))
        out.append(f"{cell}:{co[0]:+.3f}/{pred:+.3f}")
    print(q, ' '.join(out))
