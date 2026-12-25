# gapH64: window variance of the exact hull vertex count V(Y), Y uniform in [Y0, Y0 + 2 sqrt(Y0) H].
import numpy as np, json, sys
def hull_V(Y):
    z = Y**0.41; A = Y**0.5
    a = np.arange(int(np.floor(z)) + 1, int(np.floor(A)) + 1, dtype=np.int64)
    b = np.floor(Y / a).astype(np.int64) + 1
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0]-o[0])*(p[1]-o[1]) - (q[1]-o[1])*(p[0]-o[0]) <= 0: hull.pop()
            else: break
        hull.append(p)
    return len(hull)
Y0 = float(sys.argv[1]); H = float(sys.argv[2]); nY = int(sys.argv[3])
rng = np.random.default_rng(int(H) + 7)
HY = 2 * np.sqrt(Y0) * H
Ys = Y0 + HY * rng.random(nY)
V = np.array([hull_V(Y) for Y in Ys], float)
T = Y0 ** (1 / 6)
var = float(V.var(ddof=1)); se = var * np.sqrt(2 / (nY - 1))
res = dict(Y0=Y0, H=H, HY=HY, nY=nY, V_mean=float(V.mean()), var=var, var_se=se, var_over_T2=var / T ** 2, T=T)
print(json.dumps({k: round(v, 3) for k, v in res.items()}))
json.dump(res, open(f"varreal_{int(Y0)}_{int(H)}.json", "w"), indent=1)
