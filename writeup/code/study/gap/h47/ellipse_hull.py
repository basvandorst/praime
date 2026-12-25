"""gapH47: exact integer hull of r*K for K a rotated ellipse; mean of r^(-2/3) f_0 vs 0.54967*Omega(K).
Hull via per-column extreme lattice points (exact: every lattice point of a column lies between them),
then a monotone chain with exact integer cross products (collinear points are not vertices)."""
import sys, json, math
import numpy as np

A, B, ALPHA = 1.0, 0.6, 0.3
c, s = math.cos(ALPHA), math.sin(ALPHA)
# quadratic form M with x^T M x <= r^2 <=> point in rK
D = np.diag([1 / A**2, 1 / B**2])
Rm = np.array([[c, -s], [s, c]])
M = Rm @ D @ Rm.T
M11, M12, M22 = M[0, 0], M[0, 1], M[1, 1]


def omega_numeric(n=200000):
    t = np.linspace(0, 2 * np.pi, n, endpoint=False)
    # parametrise rotated ellipse, curvature kappa and ds
    x1, y1 = A * np.cos(t), B * np.sin(t)          # unrotated
    dx, dy = -A * np.sin(t), B * np.cos(t)
    ddx, ddy = -A * np.cos(t), -B * np.sin(t)
    sp = np.hypot(dx, dy)
    kappa = np.abs(dx * ddy - dy * ddx) / sp**3
    return float(np.sum(kappa ** (1 / 3) * sp) * (2 * np.pi / n))


def column_extremes(r):
    xmax = int(math.floor(r * math.sqrt(M22 / (M11 * M22 - M12**2))))  # extreme x of the ellipse
    x = np.arange(-xmax, xmax + 1, dtype=np.float64)
    disc = M12**2 * x**2 - M22 * (M11 * x**2 - r * r)
    ok = disc >= 0
    x, disc = x[ok], disc[ok]
    sq = np.sqrt(disc)
    ylo = (-M12 * x - sq) / M22
    yhi = (-M12 * x + sq) / M22
    ylo_i = np.ceil(ylo - 1e-9).astype(np.int64)
    yhi_i = np.floor(yhi + 1e-9).astype(np.int64)
    # exact-ish membership fix for the borderline tolerance
    xi = x.astype(np.int64)
    for arr, step in ((ylo_i, 1), (yhi_i, -1)):
        q = M11 * xi**2 + 2 * M12 * xi * arr + M22 * arr**2
        bad = q > r * r * (1 + 1e-13)
        arr[bad] += step
    keep = ylo_i <= yhi_i
    return xi[keep], ylo_i[keep], yhi_i[keep]


def cross(o, a, b):
    return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])


def hull_vertices(xi, ylo, yhi):
    # Andrew's monotone chain on the column extremes (exact integers); collinear points are dropped (<= 0 test)
    ps = sorted(set(zip(xi.tolist(), ylo.tolist())) | set(zip(xi.tolist(), yhi.tolist())))
    lo = []
    for p in ps:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], p) <= 0:
            lo.pop()
        lo.append(p)
    up = []
    for p in reversed(ps):
        while len(up) >= 2 and cross(up[-2], up[-1], p) <= 0:
            up.pop()
        up.append(p)
    return len(lo) - 1 + len(up) - 1


def main():
    R = int(sys.argv[1]); nr = int(sys.argv[2]); seed = int(sys.argv[3])
    rng = np.random.default_rng(seed)
    rs = rng.uniform(R, 2 * R, nr)
    vals = []
    for r in rs:
        xi, ylo, yhi = column_extremes(r)
        f0 = hull_vertices(xi, ylo, yhi)
        vals.append(f0 * r ** (-2 / 3))
    vals = np.array(vals)
    om = omega_numeric()
    pred = 0.54967 * om
    res = dict(R=R, n=nr, omega_numeric=om, omega_closed=2 * math.pi * (A * B) ** (1 / 3),
               pred=pred, mean=float(vals.mean()), se=float(vals.std(ddof=1) / math.sqrt(nr)),
               dev_pct=float(100 * (vals.mean() / pred - 1)))
    print(json.dumps(res))
    json.dump(dict(res, vals=vals.tolist(), rs=rs.tolist()), open(f"hull_R{R}.json", "w"))


if __name__ == "__main__":
    main()
