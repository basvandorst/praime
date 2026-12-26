# gapH143: window distribution of V(Y) at Y0 = 1e11, 1e12 with the h100 convention (band z = Y^0.41), accelerated walk.
import sys, math, json, numpy as np
sys.path.insert(0, '.')
import accel_walk as aw
C1 = 0.692543094
def hull_V_accel(Y):
    A = math.isqrt(Y); z = int(math.floor(Y ** 0.41))
    x0 = z + 1; y0 = Y // x0 + 1
    cnt = aw.Counter(); n = 1
    while x0 < A:
        x1, y1, q, p, k = aw.next_vertex(Y, A, x0, y0, cnt, False, None)
        n += 1; x0, y0 = x1, y1
    return n
def hull_V_ref(Y):
    z = int(math.floor(Y ** 0.41)); A = math.isqrt(Y)
    return len(aw.reference(Y, z, A))
if __name__ == '__main__':
    Y0 = int(float(sys.argv[1])); nY = int(sys.argv[2]); H = 100
    mode = sys.argv[3] if len(sys.argv) > 3 else 'run'
    if mode == 'check':
        rng = np.random.default_rng(7)
        for Y in Y0 + rng.integers(0, int(2 * math.sqrt(Y0) * H), 3):
            Y = int(Y); a = hull_V_accel(Y); r = hull_V_ref(Y); print(Y, a, r, a == r, flush=True)
        sys.exit()
    rng = np.random.default_rng(100 + len(str(Y0)))
    HY = int(2 * math.sqrt(Y0) * H)
    Ys = Y0 + rng.integers(0, HY, nY)
    V = np.array([hull_V_accel(int(Y)) for Y in Ys], float)
    T = Y0 ** (1 / 6); A = math.sqrt(Y0); z = Y0 ** 0.41
    mu = C1 * Y0 ** (1 / 3) * math.log(A / z)
    m = V.mean(); sd = V.std(ddof=1); u = (V - m) / sd
    res = dict(Y0=Y0, H=H, nY=nY, T=T, mean=float(m), sd=float(sd), var_over_T2=float(sd**2 / T**2), mu=mu, mean_over_mu=float(m / mu),
               skew=float((u**3).mean()), kurt=float((u**4).mean()), M6=float((u**6).mean()), maxabs_u=float(np.abs(u).max()),
               frac_gt2=float((np.abs(u) > 2).mean()), frac_gt3=float((np.abs(u) > 3).mean()))
    print(json.dumps(res), flush=True)
    json.dump(dict(res, V=V.tolist(), Y=[int(y) for y in Ys]), open(f"tails_{Y0}.json", "w"))
