# Theorem L for the hyperbola arc, numerically: V(Y) = vertices of the lower hull of
# {(a, floor(Y/a)+1) : a in band (Y^0.41, sqrt Y]} (h36 convention: points strictly above xy = Y).
# For random real Y in [Y0, 1.1 Y0] compare V(Y) and V(Y + dY), dY = f * Y^(1/3); count entering points.
import numpy as np, json, sys
def hull_V(Y):
    z = Y**0.41; A = Y**0.5
    a = np.arange(int(np.floor(z)) + 1, int(np.floor(A)) + 1, dtype=np.int64)
    b = np.floor(Y / a).astype(np.int64) + 1
    # lower convex hull by monotone chain (a increasing)
    pts = np.stack([a, b], 1)
    hull = []
    for p in pts:
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            # cross((q-o),(p-o)) <= 0 -> q not a strict lower-hull vertex
            if (q[0]-o[0])*(p[1]-o[1]) - (q[1]-o[1])*(p[0]-o[0]) <= 0:
                hull.pop()
            else:
                break
        hull.append(p)
    return len(hull), b
def run(Y0, nY, fracs, seed=1):
    rng = np.random.default_rng(seed)
    Ys = Y0 * (1 + 0.1 * rng.random(nY))
    out = {}
    for f in fracs:
        dV = []; ent = []; V0s = []
        for Y in Ys:
            dY = f * Y ** (1/3)
            V1, b1 = hull_V(Y); V2, b2 = hull_V(Y + dY)
            # entering points: columns where floor((Y+dY)/a) > floor(Y/a)  (b shifts up: the old lowest point is now
            # on/below the curve and a new lowest point appears) -> count columns with b2 > b1
            n = min(len(b1), len(b2)); e = int((b2[:n] > b1[:n]).sum())
            dV.append(V2 - V1); ent.append(e); V0s.append(V1)
        dV = np.array(dV); ent = np.array(ent); V0s = np.array(V0s)
        lnAz = 0.09 * np.log(Y0)
        out[f] = dict(Y0=Y0, nY=nY, dY_over_cbrt=f, V_mean=float(V0s.mean()), V_sd=float(V0s.std()),
                      max_abs_dV=int(np.abs(dV).max()), sd_dV=float(dV.std()), mean_dV=float(dV.mean()),
                      max_rel=float(np.abs(dV).max() / V0s.mean()),
                      entering_mean=float(ent.mean()), entering_pred=float(f * Y0 ** (1/3) * lnAz),
                      ratio_dV_over_entering_max=float(np.abs(dV).max() / max(1, ent.mean())))
        print(json.dumps(out[f]))
    return out
if __name__ == '__main__':
    Y0 = float(sys.argv[1]); nY = int(sys.argv[2])
    res = run(Y0, nY, [0.1, 0.5, 2.0])
    json.dump({str(k): v for k, v in res.items()}, open(f'osc_{int(Y0):d}.json', 'w'), indent=1)
