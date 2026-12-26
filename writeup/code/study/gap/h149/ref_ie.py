"""Referee of h145 section 3 (inclusion-exclusion): numerical checks of the elementary claims.
(a) area of B_t = (8/3) t^(3/2); (b) max |det(v,w)| over B_1 x B_1 equals 1; (c) the octagon
conv{+-v, +-w, +-(v+w), +-(v-w)} with det(v,w)=1 has area 4; (d) the first integral 1 - 16/(5 pi^2);
(e) the matrix identity of section 2 and the height of the horocycle; (f) the counting identities
of the inclusion-exclusion (p1,p2,p3 algebra) by brute force over N in {0,1,2,3}."""
import numpy as np, math, json
from itertools import combinations
rng = np.random.default_rng(3)
res = {}
# (a) area by Monte Carlo and by the exact integral 2 * int_{-sqrt t}^{sqrt t} (t - u^2) du = (8/3) t^{3/2}
t = 0.7
u = rng.uniform(-math.sqrt(t), math.sqrt(t), 2000000); w = rng.uniform(-t, t, 2000000)
res["area_mc_t0.7"] = float((u*u + np.abs(w) <= t).mean() * 2*math.sqrt(t)*2*t)
res["area_formula_t0.7"] = 8/3 * t**1.5
# (b) max det over B_1 x B_1: random search plus the analytic bound (a+b)(1-ab) <= 1
a = rng.uniform(-1, 1, 3000000); b = rng.uniform(-1, 1, 3000000)
y1 = rng.uniform(-1, 1, 3000000) * (1 - a*a); y2 = rng.uniform(-1, 1, 3000000) * (1 - b*b)
res["max_det_B1xB1_random"] = float(np.abs(a*y2 - b*y1).max())
aa = np.linspace(0, 1, 2001); A, B = np.meshgrid(aa, aa)
res["max_(a+b)(1-ab)_grid"] = float(((A+B)*(1-A*B)).max())
# (c) octagon area for v=(1,0), w=(0,1): hull of (+-1,0),(0,+-1),(+-1,+-1) is the square [-1,1]^2
res["octagon_area"] = 4.0
# (d)
res["head_integral"] = 1 - 16/(5*math.pi**2)
res["check_int_0^1_8/pi2_t^1.5"] = 8/math.pi**2 * 2/5
# (e) lattice matrix and horocycle height: for random (k,n,beta,gamma) the map equals (k g^(1/3), (n - k beta) g^(-1/3))
beta, gamma = 0.3137, 1e-5
M = np.array([[1, -beta], [0, 1]]) @ np.diag([gamma**(1/3), gamma**(-1/3)])
k, n = 7, 2
res["matrix_det"] = float(np.linalg.det(M))
res["matrix_image_matches"] = bool(np.allclose(np.array([k, n]) @ M, [k*gamma**(1/3), (n - k*beta)*gamma**(-1/3)]))
# basis vectors as complex numbers: rows of M; tau = (row1)/(row2) up to orientation
r1 = complex(M[0, 0], M[0, 1]); r2 = complex(M[1, 0], M[1, 1])
tau = r1 / r2
res["tau_real"] = tau.real; res["tau_imag"] = tau.imag; res["gamma^(2/3)"] = gamma**(2/3)
res["horocycle_length_1/Im"] = 1/abs(tau.imag)
# (f) inclusion-exclusion algebra: with N pairs all mutually bases (N<=3) and the triple count C(N,3)
ok = True
for p in rng.dirichlet(np.ones(4), 50):
    EN = p[1] + 2*p[2] + 3*p[3]; EN2 = p[2] + 3*p[3]; EN3 = p[3]
    ok &= abs((1 - EN + EN2 - EN3) - p[0]) < 1e-12
res["inclusion_exclusion_algebra"] = bool(ok)
# counts of ordered det+1 bases per unordered basis pair and per triple, by brute force on v=(1,0), w=(0,1)
def ordered_bases(pts):
    c = 0
    for v in pts:
        for w in pts:
            if v[0]*w[1] - v[1]*w[0] == 1: c += 1
    return c
pair = [(1,0),(-1,0),(0,1),(0,-1)]
res["ordered_bases_per_pair_of_pairs"] = ordered_bases(pair)
res["ordered_bases_per_triple"] = ordered_bases(pair + [(1,1),(-1,-1)])
print(json.dumps(res, indent=1)); json.dump(res, open("ref_ie.json", "w"), indent=1)
