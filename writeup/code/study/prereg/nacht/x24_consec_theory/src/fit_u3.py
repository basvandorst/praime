import sys, json
from math import log, exp, gcd
sys.path.insert(0, '/home/bas/tien-experimenten/nacht/x24_consec_theory/src')
from lsq import lstsq
Q = int(sys.argv[1]); f = sys.argv[2]
ys, W, s2 = [], [], []
for line in open(f):
    w = line.split()
    if w[0] == 'Q': continue
    ys.append(int(w[0])); W.append([float(x) for x in w[1:1 + Q]]); s2.append(float(w[1 + Q]))
N = ys[-1]
Hs = [15, 20, 30, 40, 60, 80, 100, 130, 160, 200, 240, N / 37]
E = {H: [exp(-y / H) for y in ys] for H in Hs}
C = json.load(open('/home/bas/tien-experimenten/nacht/x21_consec2/data/los_constants.json'))
phi = sum(1 for a in range(1, Q + 1) if gcd(a, Q) == 1)
print("pair check at H=%.0f: S0(q,w;H)+(phi/2q)[w=0]logH vs LOS S0c" % Hs[-1])
H = Hs[-1]
for w in range(Q):
    v = sum(s2[i] * E[H][i] for i in range(len(ys)) if ys[i] % Q == w) + (phi / (2 * Q) * log(H) if w == 0 else 0)
    print(w, round(v, 5), C.get(str(Q), {}).get('S0c', {}).get(str(w)))
print("anchored U_{w1,w2}(H) = sum_{t1<t2, t1=w1, t2=w2} u3(0,t1,t2) e^{-t2/H}: fit A L^2 + B L + C + D/H")
out = {}
for w1 in range(Q):
    for w2 in range(Q):
        U = [sum(W[i][w1] * E[H][i] for i in range(len(ys)) if ys[i] % Q == w2) for H in Hs]
        if max(abs(u) for u in U) < 1e-12: continue
        X = [[log(H) ** 2, log(H), 1.0, 1 / H] for H in Hs]
        co, res = lstsq(X, U)
        out[f"{w1},{w2}"] = co
        print(f"w1={w1} w2={w2}  A={co[0]:+.5f} B={co[1]:+.5f} C={co[2]:+.5f} D={co[3]:+.3f}  maxres={max(abs(r) for r in res):.1e}  U(Hmax)={U[-1]:+.5f}")
json.dump(out, open(f.replace('.txt', '_fit.json'), 'w'))
