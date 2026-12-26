# gapH133 step 4: single-Y block deviations against the discrepancy of (alpha_x, beta'_x) = ({Y/x}, {Y/x^2}).
import math, json, sys, numpy as np
cp = 0.692543094
Y = int(float(sys.argv[1]))
z = int(round(Y ** (1 / 3))); A = math.isqrt(Y)
xs = np.arange(z + 1, A + 1, dtype=np.int64)
ys = Y // xs + 1
# lower hull (monotone chain), strict vertices
hull = []
for x, y in zip(xs.tolist(), ys.tolist()):
    while len(hull) >= 2:
        (ox, oy), (qx, qy) = hull[-2], hull[-1]
        if (qx - ox) * (y - oy) - (qy - oy) * (x - ox) <= 0: hull.pop()
        else: break
    hull.append((x, y))
vx = np.array([h[0] for h in hull])
res = []
o = 0
while z * 2 ** o < A:
    X = z * 2 ** o; X2 = min(2 * X, A + 1)
    sel = xs[(xs >= X) & (xs < X2)]
    N = len(sel)
    V = int(((vx >= X) & (vx < X2)).sum())
    law = cp * Y ** (1 / 3) * math.log(X2 / X)
    # residues
    al = (Y % sel) / sel
    be = np.mod(Y / sel.astype(float) / sel.astype(float), 1.0)
    # star discrepancy estimate on a 50x50 grid of anchored boxes
    G = 50
    Dstar = 0.0
    for i in range(1, G + 1):
        a = i / G
        ma = al <= a
        for j in range(1, G + 1):
            b = j / G
            F = np.count_nonzero(ma & (be <= b)) / N
            Dstar = max(Dstar, abs(F - a * b))
    # one-dimensional discrepancies
    Da = max(abs(np.count_nonzero(al <= i / G) / N - i / G) for i in range(1, G + 1))
    Db = max(abs(np.count_nonzero(be <= i / G) / N - i / G) for i in range(1, G + 1))
    R = 2 * X ** 1.5 / math.sqrt(Y)
    res.append(dict(octave=o, X=int(X), N=int(N), V=V, law=law, dev=V - law, rel=(V - law) / law, Dstar=Dstar,
                    D_alpha=Da, D_beta=Db, N_Dstar=N * Dstar, R=R))
    print(f"block [{X},{X2}): N={N} V={V} law={law:.1f} dev={V-law:+.1f} ({(V-law)/law:+.3f}) D*={Dstar:.4f} "
          f"D_a={Da:.4f} D_b={Db:.4f} N D*={N*Dstar:.1f} R={R:.1f}")
    o += 1
Vt = len(hull); mu = cp * Y ** (1 / 3) * math.log(A / z)
print(f"total V={Vt} mu={mu:.1f} ratio={Vt/mu:.4f}")
json.dump(dict(Y=Y, z=z, A=A, V=Vt, mu=mu, blocks=res), open(f"step4_{Y}.json", "w"), indent=1)
