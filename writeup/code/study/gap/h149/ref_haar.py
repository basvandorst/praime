"""Referee of h145 sections 2-3: Haar Monte Carlo of F(L) = min_{v in L\0} (u^2 + |w|) over
unimodular lattices (Iwasawa parametrisation of the fundamental domain), and the derived
checks: P(F > 1) = 1 - 8/pi^2, tail integral E[max(F-1,0)], max F vs (3/2)^(2/3).
Independent of h145's mc_lattice.py."""
import numpy as np, json, sys, math

rng = np.random.default_rng(20261226)
N = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
T = 1.5 ** (2/3)

def sample_tau(n):
    # Haar on SL(2,Z)\SL(2,R): tau = x + i y in the fundamental domain with density dx dy / y^2,
    # times an independent rotation theta uniform in [0, 2 pi).
    xs = np.empty(0); ys = np.empty(0)
    while xs.size < n:
        m = 2 * (n - xs.size) + 100
        x = rng.uniform(-0.5, 0.5, m)
        y = (math.sqrt(3)/2) / rng.uniform(0, 1, m)     # density ~ 1/y^2 on [sqrt3/2, inf)
        ok = x*x + y*y >= 1
        xs = np.concatenate([xs, x[ok]]); ys = np.concatenate([ys, y[ok]])
    return xs[:n], ys[:n]

def F_of(x, y, th):
    # basis of a covolume-1 lattice: e1 = (1,0)/sqrt(y), e2 = (x, y)/sqrt(y), rotated by th
    c, s = math.cos(th), math.sin(th)
    e1 = np.array([c, s]) / math.sqrt(y)
    e2 = np.array([x*c - y*s, x*s + y*c]) / math.sqrt(y)
    # all points a e1 + b e2 with u^2 + |w| <= T lie in the box |u| <= sqrt(T), |w| <= T;
    # pull the box back to coefficient space: (a, b) = (u, w) G^{-1}
    G = np.array([e1, e2]); Gi = np.linalg.inv(G)
    corners = np.array([[su*math.sqrt(T), sw*T] for su in (-1, 1) for sw in (-1, 1)]) @ Gi
    a0, a1 = int(math.floor(corners[:, 0].min())), int(math.ceil(corners[:, 0].max()))
    b0, b1 = int(math.floor(corners[:, 1].min())), int(math.ceil(corners[:, 1].max()))
    A, B = np.meshgrid(np.arange(a0, a1 + 1), np.arange(b0, b1 + 1), indexing="ij")
    A = A.ravel(); B = B.ravel()
    nz = (A != 0) | (B != 0)
    A = A[nz]; B = B[nz]
    U = A*e1[0] + B*e2[0]; W = A*e1[1] + B*e2[1]
    return float(np.min(U*U + np.abs(W)))

xs, ys = sample_tau(N)
ths = rng.uniform(0, 2*math.pi, N)
F = np.array([F_of(xs[i], ys[i], ths[i]) for i in range(N)])
mean = F.mean(); se = F.std(ddof=1) / math.sqrt(N)
tail1 = (F > 1).mean(); tail1_se = math.sqrt(tail1*(1-tail1)/N)
excess = np.maximum(F - 1, 0); exm = excess.mean(); exse = excess.std(ddof=1)/math.sqrt(N)
res = dict(N=N, mean_F=mean, se=se, cprime=0.6925430942, z=(mean-0.6925430942)/se,
           P_F_gt_1=tail1, P_F_gt_1_se=tail1_se, formula_1_minus_8_over_pi2=1-8/math.pi**2,
           tail_integral=exm, tail_se=exse, h145_tail=0.0167738,
           maxF=float(F.max()), minkowski_T=T, head_integral=1-16/(5*math.pi**2))
print(json.dumps(res, indent=1))
json.dump(res, open("ref_haar.json", "w"), indent=1)
