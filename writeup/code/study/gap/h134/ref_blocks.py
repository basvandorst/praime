# gapH134 item 6: block counts and discrepancies at Y = 10^9 + 7 (own code), three blocks.
import math, json, numpy as np
Y = 10 ** 9 + 7; cp = 0.692543094
z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)
xs = np.arange(z + 1, A + 1, dtype=np.int64); ys = Y // xs + 1
hull = []
for x, y in zip(xs.tolist(), ys.tolist()):
    while len(hull) >= 2:
        (ox, oy), (qx, qy) = hull[-2], hull[-1]
        if (qx - ox) * (y - oy) - (qy - oy) * (x - ox) <= 0: hull.pop()
        else: break
    hull.append((x, y))
vx = np.array([h[0] for h in hull])
out = []
for X in [2 * z, 8 * z, 16 * z]:
    X2 = min(2 * X, A + 1)
    sel = xs[(xs >= X) & (xs < X2)]; N = len(sel)
    V = int(((vx >= X) & (vx < X2)).sum()); law = cp * Y ** (1 / 3) * math.log(X2 / X)
    al = (Y % sel) / sel
    be = np.mod((Y % (sel * sel)) / (sel.astype(float) ** 2), 1.0)
    G = 40
    Da = max(abs(np.count_nonzero(al <= i / G) / N - i / G) for i in range(1, G + 1))
    Db = max(abs(np.count_nonzero(be <= i / G) / N - i / G) for i in range(1, G + 1))
    Ds = max(abs(np.count_nonzero((al <= i / G) & (be <= j / G)) / N - i * j / G / G) for i in range(1, G + 1) for j in range(1, G + 1))
    out.append(dict(X=X, N=N, V=V, law=law, rel=(V - law) / law, D_alpha=Da, D_beta=Db, Dstar=Ds))
    print(f"[{X},{X2}): N={N} V={V} law={law:.1f} rel={(V-law)/law:+.3f} D_a={Da:.4f} D_b={Db:.4f} D*={Ds:.4f}")
print("total V", len(hull), "mu", cp * Y ** (1 / 3) * math.log(A / z))
json.dump(out, open("blocks_1e9.json", "w"), indent=1)
