"""Lemma R, shape factor: Lebesgue measure (dx dy, and Haar dx dy/y^2) of {z in Omega : |R(z) - rho| <= eps},
R(z) = |z||z-1|/(2 y^{3/2}) = circumradius of the basis triangle (0, u, v) of the unimodular lattice with
u = y^{-1/2}(1,0), v = y^{-1/2}(x,y); Omega = {sides < 2} = {y > 1/4, |z|^2 < 4y, |z-1|^2 < 4y}.
Also: the gradient of R, its unique critical point z0 = e^{i pi/3} (R(z0) = rho_* = 0.6204), the Hessian there,
and the minimum of |grad R| / |z - z0| on Omega (grid)."""
import numpy as np, json
h = 2e-3
xs = np.arange(-2.5, 3.5, h); ys = np.arange(0.25, 4.2, h)
X, Y = np.meshgrid(xs, ys)
A = X * X + Y * Y; Bq = (X - 1) ** 2 + Y * Y
Om = (Y > 0.25) & (A < 4 * Y) & (Bq < 4 * Y)
R = np.sqrt(A * Bq) / (2 * Y ** 1.5)
# gradient of log R
gx = X / A + (X - 1) / Bq; gy = Y / A + Y / Bq - 1.5 / Y
gradR = R * np.hypot(gx, gy)
z0 = np.array([0.5, np.sqrt(3) / 2]); dist = np.hypot(X - z0[0], Y - z0[1])
ratio = np.where(Om & (dist > 1e-9), gradR / np.maximum(dist, 1e-12), np.inf)
out = dict(Rmin_on_Omega=float(R[Om].min()), rho_star=float(np.sqrt(2 / (3 * np.sqrt(3)))),
           min_grad_over_dist=float(ratio[Om].min()), area_Omega=float(Om.sum() * h * h))
# Hessian at z0 of R (numerical)
def Rf(x, y): return np.sqrt((x * x + y * y) * ((x - 1) ** 2 + y * y)) / (2 * y ** 1.5)
e = 1e-4
Hxx = (Rf(z0[0] + e, z0[1]) - 2 * Rf(*z0) + Rf(z0[0] - e, z0[1])) / e ** 2
Hyy = (Rf(z0[0], z0[1] + e) - 2 * Rf(*z0) + Rf(z0[0], z0[1] - e)) / e ** 2
Hxy = (Rf(z0[0] + e, z0[1] + e) - Rf(z0[0] + e, z0[1] - e) - Rf(z0[0] - e, z0[1] + e) + Rf(z0[0] - e, z0[1] - e)) / (4 * e * e)
out['Hessian_z0'] = [float(Hxx), float(Hxy), float(Hyy)]
res = {}
for rho in [0.62, 0.6204, 0.65, 0.70, 0.80, 1.0]:
    row = {}
    for eps in [0.04, 0.02, 0.01, 0.005]:
        m = Om & (np.abs(R - rho) <= eps)
        row[str(eps)] = dict(leb_over_eps=float(m.sum() * h * h / eps), haar_over_eps=float((1 / Y[m] ** 2).sum() * h * h / eps))
    res[str(rho)] = row
out['levelset'] = res
# area-1 triangles: covolume-2 lattices, circumradius sqrt(2) R(z): condition |sqrt2 R - rho| <= eps, sides < 2 means
# |u|^2 = 2/y < 4 etc: Omega_2 = {y > 1/2, |z|^2 < 2y, |z-1|^2 < 2y}
Om2 = (Y > 0.5) & (A < 2 * Y) & (Bq < 2 * Y)
res2 = {}
for rho in [0.90, 1.0]:
    row = {}
    for eps in [0.02, 0.01, 0.005]:
        m = Om2 & (np.abs(np.sqrt(2) * R - rho) <= eps)
        row[str(eps)] = float(m.sum() * h * h / eps)
    res2[str(rho)] = row
out['levelset_area1'] = res2
out['min_sqrt2R_on_Omega2'] = float((np.sqrt(2) * R)[Om2].min()) if Om2.any() else None
print(json.dumps(out, indent=1))
json.dump(out, open('levelset_out.json', 'w'), indent=1)
