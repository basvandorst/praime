#!/usr/bin/env python3
"""gapH117: extremes of the exact hull vertex count V(Y) over the locator band z = Y^(1/3) < x <= sqrt(Y).
usage: extremes.py Y0 n out.json      -> all Y in [Y0, Y0+n): V, mean, sd, extremes, divisor counts
       extremes.py special Y1 Y2 ... out.json -> V(Y) for listed Y with a local window (n=400) for mean/sd
"""
import numpy as np, json, sys, math

def hull_pts(Y, z=None, A=None):
    if z is None: z = int(round(Y ** (1 / 3)))
    if A is None: A = int(math.isqrt(Y))
    a = np.arange(z + 1, A + 1, dtype=np.int64)
    b = (Y // a) + 1
    hull = []
    for p in zip(a.tolist(), b.tolist()):
        while len(hull) >= 2:
            o, q = hull[-2], hull[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0: hull.pop()
            else: break
        hull.append(p)
    return hull

def V(Y): return len(hull_pts(Y))

def ndiv_band(Y):
    z = int(round(Y ** (1 / 3))); A = math.isqrt(Y); c = 0
    d = z + 1
    # divisors of Y in (z, A]
    r = A
    for d in range(z + 1, A + 1):
        if Y % d == 0: c += 1
    return c

def ndiv(Y):
    c = 0; d = 1
    while d * d <= Y:
        if Y % d == 0: c += 1 if d * d == Y else 2
        d += 1
    return c

def strip_points(Y, W):
    # lattice points (x, y) with z < x <= A, Y < x*y <= Y+W  == sum over j<=W of band divisors of Y+j
    return sum(ndiv_band(Y + j) for j in range(1, W + 1))

if __name__ != '__main__':
    pass
elif sys.argv[1] == 'special':
    Ys = [int(float(s)) for s in sys.argv[2:-1]]; out = sys.argv[-1]; res = []
    for Y in Ys:
        n = 400
        W = np.array([V(Y + k - n // 2) for k in range(n)], float)
        m, sd = W.mean(), W.std(ddof=1)
        v = V(Y)
        res.append(dict(Y=Y, V=v, mean=m, sd=sd, u=(v - m) / sd, ratio=v / m, d=ndiv(Y), dband=ndiv_band(Y),
                        T=Y ** (1 / 6), law=0.692543 * Y ** (1 / 3) * math.log(Y ** 0.5 / Y ** (1 / 3))))
        print(json.dumps(res[-1]))
    json.dump(res, open(out, 'w'))
else:
    Y0 = int(float(sys.argv[1])); n = int(sys.argv[2]); out = sys.argv[3]
    Ys = np.arange(Y0, Y0 + n)
    Vs = np.array([V(int(Y)) for Y in Ys], float)
    m, sd = Vs.mean(), Vs.std(ddof=1); u = (Vs - m) / sd
    imax, imin = int(u.argmax()), int(u.argmin())
    top = np.argsort(-u)[:8]
    db = np.array([ndiv_band(int(Y)) for Y in Ys], float)
    dd = np.array([ndiv(int(Y)) for Y in Ys], float)
    cor_db = float(np.corrcoef(Vs, db)[0, 1]); cor_dd = float(np.corrcoef(Vs, dd)[0, 1])
    # strip points for W = 1..4: sum of band divisors of Y+1..Y+W
    sp = np.array([db[i + 1:i + 5].sum() if i + 5 <= n else np.nan for i in range(n)])
    ok = ~np.isnan(sp)
    cor_sp = float(np.corrcoef(Vs[ok], sp[ok])[0, 1])
    # linear regression of V on db
    slope = float(np.polyfit(db, Vs, 1)[0])
    res = dict(Y0=Y0, n=n, T=Y0 ** (1 / 6), mean=float(m), sd=float(sd), sd_over_T=float(sd / Y0 ** (1 / 6)),
               law=0.692543 * Y0 ** (1 / 3) * math.log(Y0 ** (1 / 6)), max=float(Vs.max()), min=float(Vs.min()),
               umax=float(u.max()), umin=float(u.min()), Ymax=int(Ys[imax]), Ymin=int(Ys[imin]),
               max_over_mean=float(Vs.max() / m), dband_at_max=float(db[imax]), d_at_max=float(dd[imax]),
               dband_mean=float(db.mean()), cor_V_dband=cor_db, cor_V_d=cor_dd, cor_V_strip4=cor_sp,
               slope_V_per_banddivisor=slope,
               top8=[dict(Y=int(Ys[i]), V=float(Vs[i]), u=float(u[i]), dband=float(db[i]), d=float(dd[i])) for i in top])
    print(json.dumps(res, indent=1))
    json.dump(dict(res, V=Vs.tolist(), db=db.tolist()), open(out, 'w'))
