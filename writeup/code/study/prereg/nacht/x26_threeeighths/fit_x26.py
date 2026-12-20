import sys, json
from math import log, exp
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from lsq import lstsq
Q = int(sys.argv[1]); f = sys.argv[2]
ys, W = [], []
for line in open(f):
    w = line.split()
    if w[0] == 'Q': continue
    ys.append(int(w[0])); W.append([float(x) for x in w[1:1 + Q]])
N = ys[-1]
Hmin, Hmax = 30.0, N / 37.0
Hs = [Hmin * (Hmax / Hmin) ** (k / 11) for k in range(12)]
E = {H: [exp(-y / H) for y in ys] for H in Hs}
out = {}
print("Q %d N %d H grid %.1f..%.1f (12 geometric points), basis log^2 H, log H, 1, 1/H" % (Q, N, Hs[0], Hs[-1]))
for w1 in range(Q):
    for w2 in range(Q):
        U = [sum(W[i][w1] * E[H][i] for i in range(len(ys)) if ys[i] % Q == w2) for H in Hs]
        if max(abs(u) for u in U) < 1e-12: continue
        X = [[log(H) ** 2, log(H), 1.0, 1 / H] for H in Hs]
        co, res = lstsq(X, U)
        out[f"{w1},{w2}"] = co
        print(f"w1={w1} w2={w2}  A={co[0]:+.5f} B={co[1]:+.5f} C={co[2]:+.5f} D={co[3]:+.3f}  maxres={max(abs(r) for r in res):.1e}  U(Hmax)={U[-1]:+.5f}")
A00 = out.get("0,0", [0])[0]
off = {k: v[0] for k, v in out.items() if k != "0,0"}
if off:
    k = max(off, key=lambda k: abs(off[k]))
    print(f"A00={A00:.5f}  max off-class |A|={abs(off[k]):.5f} at {k}  ratio={abs(off[k]) / A00:.3f}")
import os
json.dump(out, open(os.path.basename(f).replace('.txt', '_fit26.json'), 'w'))
