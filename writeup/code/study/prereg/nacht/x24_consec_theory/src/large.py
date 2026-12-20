import sys
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from common import *
from lsq import lstsq
q = int(sys.argv[1]); f = sys.argv[2]
C = load_const()[str(q)]
S = load_soe(q, f)
f_ = phi(q); g = q / f_
cell = tuple(int(x) for x in sys.argv[3].split(','))
c1 = C['c1'][f"{cell[0]},{cell[1]}"]; c2 = C['c2'][f"{cell[0]},{cell[1]}"]
d1 = 3 / 8 * (1 - f_ * (cell[0] == cell[1]))
rows = []
for L in sorted(S):
    t = S[L]
    lin = norm({k: v[0] for k, v in t.items()}, q)[cell]
    lw = norm({k: v[0] + v[1] for k, v in t.items()}, q)[cell]
    soe = norm({k: v[0] + v[1] + v[2] for k, v in t.items()}, q)[cell]
    H = g / (-log(1 - g / L)); La = log(H)
    first = (c1 * La + c2) / H
    rows.append((L, H, La, H * H * (lin - first), H * H * (lw - first), H * H * (soe - lw), d1 * La * La))
print(f"q={q} cell={cell} c1={c1:+.4f} c2={c2:+.4f} predicted d1={d1:+.4f}")
print("   L      Lam   H^2(PAIR-1st)  H^2(PAIR+W-1st)  H^2*T3   d1*Lam^2")
for r in rows: print(f"{r[0]:6.1f} {r[2]:6.3f} {r[3]:+12.4f} {r[4]:+12.4f} {r[5]:+10.4f} {r[6]:+10.4f}")
for idx, name in ((3, 'PAIR'), (4, 'PAIR+W'), (5, 'T3')):
    X = [[r[2] ** 2, r[2], 1.0, r[2] ** 3 / r[1]] for r in rows]
    co, res = lstsq(X, [r[idx] for r in rows])
    X2 = [[r[2], 1.0, r[2] ** 3 / r[1]] for r in rows]
    co2, res2 = lstsq(X2, [r[idx] - (d1 * r[2] ** 2 if name == 'T3' else 0) for r in rows])
    print(f"{name}: free fit Lam^2 {co[0]:+.4f} Lam {co[1]:+.4f} 1 {co[2]:+.4f} Lam^3/H {co[3]:+.3f} | with Lam^2 fixed ({d1 if name=='T3' else 0:+.4f}): Lam {co2[0]:+.4f} 1 {co2[1]:+.4f} Lam^3/H {co2[2]:+.3f} maxres {max(abs(x) for x in res2):.1e}")
