# gapH100: window distribution of the exact hull vertex count V(Y) at three scales (tails, kurtosis, log-MGF).
import numpy as np, json, sys
def hull_V(Y):
    z = Y**0.41; A = Y**0.5
    a = np.arange(int(np.floor(z)) + 1, int(np.floor(A)) + 1, dtype=np.int64)
    b = (Y // a) + 1
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0]-o[0])*(p[1]-o[1]) - (q[1]-o[1])*(p[0]-o[0]) <= 0: hull.pop()
            else: break
        hull.append(p)
    return len(hull)
Y0 = int(float(sys.argv[1])); H = 100; nY = int(sys.argv[2])
rng = np.random.default_rng(100 + len(str(Y0)))
HY = int(2 * np.sqrt(Y0) * H)
Ys = Y0 + rng.integers(0, HY, nY)
V = np.array([hull_V(int(Y)) for Y in Ys], float)
T = Y0 ** (1 / 6)
m = V.mean(); sd = V.std(ddof=1); u = (V - m) / sd
kurt = float((u**4).mean()); skew = float((u**3).mean())
L = {t: float(np.log(np.exp(t * u).mean())) for t in (1.0, 2.0, -1.0, -2.0)}
res = dict(Y0=Y0, H=H, nY=nY, T=T, mean=float(m), sd=float(sd), var_over_T2=float(sd**2 / T**2),
           skew=skew, kurt=kurt, maxabs_u=float(np.abs(u).max()), L=L,
           frac_gt2=float((np.abs(u) > 2).mean()), frac_gt3=float((np.abs(u) > 3).mean()),
           K1=2.7 <= kurt <= 3.3, K2=float(np.abs(u).max()) <= 4.5,
           K3=abs(L[1.0] - 0.5) <= 0.08 and abs(L[2.0] - 2) <= 0.35)
print(json.dumps(res))
json.dump(dict(res, V=V.tolist(), Y=[int(y) for y in Ys]), open(f"tails_{Y0}.json", "w"))
