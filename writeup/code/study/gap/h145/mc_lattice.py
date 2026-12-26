# gapH145: Monte Carlo of E_Haar F(L), F(L) = min_{v in L\0} (u^2 + |w|), over Haar-random unimodular lattices.
# Sampling: tau in the SL(2,Z) fundamental domain with density 3/(pi y^2), basis (1,0),(x,y) scaled by y^{-1/2}, uniform rotation.
import numpy as np, json, sys
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 1)
N = int(float(sys.argv[1])) if len(sys.argv) > 1 else 10**6

def sample_tau(N):
    # rejection: x uniform in [-1/2,1/2], y with density 3/(pi y^2) on [sqrt(3)/2, inf) restricted to |tau| >= 1
    out_x = np.empty(0); out_y = np.empty(0)
    while len(out_x) < N:
        M = 2 * (N - len(out_x)) + 1000
        x = rng.uniform(-0.5, 0.5, M)
        y0 = np.sqrt(3) / 2
        # y with density c/y^2 on [y0, inf): inverse cdf y = y0 / (1 - U)
        y = y0 / (1 - rng.uniform(0, 1, M))
        keep = x * x + y * y >= 1
        out_x = np.concatenate([out_x, x[keep]]); out_y = np.concatenate([out_y, y[keep]])
    return out_x[:N], out_y[:N]

def F_of_lattice(x, y, th, K=6):
    # basis b1 = (1,0)/sqrt(y), b2 = (x,y)/sqrt(y), rotated by th; enumerate a,b in [-K,K]
    s = 1 / np.sqrt(y)
    c, sn = np.cos(th), np.sin(th)
    b1u = s * c; b1w = s * sn
    b2u = s * (x * c - y * sn); b2w = s * (x * sn + y * c)
    best = np.full(len(x), np.inf)
    for a in range(-K, K + 1):
        for b in range(-K, K + 1):
            if a == 0 and b == 0: continue
            u = a * b1u + b * b2u; w = a * b1w + b * b2w
            best = np.minimum(best, u * u + np.abs(w))
    return best

chunks = 20
vals = []
for _ in range(chunks):
    x, y = sample_tau(N // chunks)
    th = rng.uniform(0, 2 * np.pi, len(x))
    vals.append(F_of_lattice(x, y, th))
F = np.concatenate(vals)
I = 2.712521697793
cprime = 2 ** (4 / 3) * I / np.pi ** 2
res = dict(N=len(F), mean=float(F.mean()), se=float(F.std() / np.sqrt(len(F))), max=float(F.max()),
           minkowski_bound=(1.5) ** (2 / 3), cprime=cprime,
           tail=[(t, float((F > t).mean())) for t in (0.3, 0.6, 0.8255, 0.9, 1.0, 1.1, 1.2, 1.3)])
print(json.dumps(res, indent=1))
json.dump(res, open("mc_lattice.json", "w"), indent=1)
