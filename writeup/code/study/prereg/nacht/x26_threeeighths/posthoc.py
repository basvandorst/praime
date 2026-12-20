import sys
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
Hs = [30.0 * ((N / 37.0) / 30.0) ** (k / 11) for k in range(12)]
E = {H: [exp(-y / H) for y in ys] for H in Hs}
def U(w1, w2):
    return [sum(W[i][w1] * E[H][i] for i in range(len(ys)) if ys[i] % Q == w2) for H in Hs]
tot = [0.0] * len(Hs); u00 = U(0, 0)
for w1 in range(Q):
    for w2 in range(Q):
        u = U(w1, w2); tot = [a + b for a, b in zip(tot, u)]
off = [a - b for a, b in zip(tot, u00)]
X4 = [[log(H) ** 2, log(H), 1.0, 1 / H] for H in Hs]
for name, v in (("total", tot), ("(0,0)", u00), ("sum of off-class", off)):
    co, res = lstsq(X4, v)
    print(f"{name:18s} A={co[0]:+.5f} B={co[1]:+.5f} C={co[2]:+.5f} D={co[3]:+.3f} maxres={max(abs(r) for r in res):.1e}")
