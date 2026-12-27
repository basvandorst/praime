import math, json
import numpy as np

def pipeline(Y, dt):
    X = math.isqrt(Y)
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    x2 = xs * xs
    alpha = (Y % xs).astype(dt) / xs.astype(dt)
    beta = (Y % x2).astype(dt) / x2.astype(dt)
    gam = dt(Y) / xs.astype(dt) ** 3
    gmin = Y / (2.0 * X) ** 3
    W = int(1.145 * gmin ** (-1 / 3)) + 2
    best = np.full(xs.shape, dt(np.inf)); kmin = np.ones(xs.shape, dtype=np.int64)
    for k in range(1, W + 1):
        t = np.mod(k * beta, dt(1.0))
        v = (k * k) * gam + np.minimum(t, dt(1.0) - t)
        up = v < best; best[up] = v[up]; kmin[up] = k
    u = alpha - (dt(1.0) - best)
    psi = (u - np.floor(u)) - dt(0.5)
    k = kmin
    j = np.rint(k * beta).astype(np.int64) % k
    n = np.rint(np.asarray(dt(Y) / x2.astype(dt) - j / k.astype(dt), dtype=np.float64)).astype(np.int64)
    key = k * 10**12 + n * 10**6 + j
    uniq, inv = np.unique(key, return_inverse=True)
    cnt = np.bincount(inv).astype(np.float64)
    xc = np.bincount(inv, weights=xs.astype(np.float64)) / cnt
    kk = (uniq // 10**12).astype(np.int64)
    narrow = kk > 0.44 * (Y / xc**3) ** (-1 / 6)
    return u[narrow[inv]], int(narrow.sum())

def stats(u, M=2000):
    u = np.asarray(u, dtype=np.longdouble); N = len(u)
    tot = 0.0; mx = 0.0
    for m in range(1, M + 1):
        ph = np.mod(m * u, np.longdouble(1.0)) * np.longdouble(2 * math.pi)
        a = float(np.cos(ph).sum()); b = float(np.sin(ph).sum())
        v = (a * a + b * b) / N
        tot += v; mx = max(mx, v)
    return tot / M, mx, N

Y = 10**9
u64, n64 = pipeline(Y, np.float64)
u128, n128 = pipeline(Y, np.longdouble)
print('narrow passages: float64 %d, float128 %d ; |N| %d vs %d' % (n64, n128, len(u64), len(u128)))
r64 = stats(u64); r128 = stats(u128)
print('R_cum(2000):  float64 %.6f   float128 %.6f   rel diff %.3e'
      % (r64[0], r128[0], abs(r64[0] - r128[0]) / r128[0]))
print('max R_m:      float64 %.4f     float128 %.4f     rel diff %.3e'
      % (r64[1], r128[1], abs(r64[1] - r128[1]) / r128[1]))
# high-m stress: max |T_m| for m up to 2^18 on a sample
rng = np.random.default_rng(310); ms = rng.integers(2**17, 2**18, 64)
def mx_high(u):
    u = np.asarray(u, dtype=np.longdouble); N = len(u); best = 0.0
    for m in ms:
        ph = np.mod(int(m) * u, np.longdouble(1.0)) * np.longdouble(2 * math.pi)
        a = float(np.cos(ph).sum()); b = float(np.sin(ph).sum())
        best = max(best, (a * a + b * b) / N)
    return best
h64, h128 = mx_high(u64), mx_high(u128)
print('max R_m, m in [2^17,2^18): float64 %.4f  float128 %.4f  rel diff %.3e'
      % (h64, h128, abs(h64 - h128) / h128))
json.dump(dict(Y=Y, n64=n64, n128=n128, R64=r64[0], R128=r128[0],
               mx64=r64[1], mx128=r128[1], h64=h64, h128=h128), open('p8.json', 'w'), indent=1)
