#!/usr/bin/env python3
# gapH135: Lemma I (vertex set in alpha at fixed beta' is [a(beta'), 1)) and the variation of a(beta').
# Local model (h133 Lemma 1): heights h_k = floor(alpha - k beta' + k^2 gamma), |k| <= W = 1.5 R + 3, R = 2/sqrt(gamma).
# Point 0 is a strict vertex of the lower hull iff min_{k>0} d_k/k > max_{j>0} (-d_{-j}/j), d_k = h_k - h_0.
import numpy as np, json, sys, time
rng = np.random.default_rng(int(sys.argv[2]) if len(sys.argv) > 2 else 135)
R = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
gamma = 4.0 / R**2; W = int(1.5 * R) + 3
ks = np.arange(-W, W + 1); kp = ks[ks > 0]; kn = -ks[ks < 0]  # positive offsets

def status(alpha, bp):
    """alpha, bp arrays of equal shape (...,). Returns boolean vertex status at 0 (vectorised over leading axis)."""
    a = alpha[:, None]; b = bp[:, None]
    hp = np.floor(a - kp[None, :] * b + kp[None, :]**2 * gamma)      # right points
    hn = np.floor(a + kn[None, :] * b + kn[None, :]**2 * gamma)      # left points (k = -j)
    h0 = np.floor(a)
    sR = ((hp - h0) / kp[None, :]).min(axis=1)
    sL = (-(hn - h0) / kn[None, :]).max(axis=1)
    return sR > sL + 1e-12

def a_of_beta(bp):
    """Endpoint a(beta') in [0,1]: inf alpha in [0,1) with vertex status (1 if never). Binary search over the sorted thresholds."""
    n = len(bp); b = bp[:, None]
    c = -ks[None, :] * b + ks[None, :]**2 * gamma
    t = np.sort(1.0 - np.mod(c, 1.0), axis=1)          # thresholds where each h_k jumps
    t = np.concatenate([np.zeros((n, 1)), t, np.ones((n, 1))], axis=1)  # candidates include 0 and 1
    lo = np.zeros(n, int); hi = np.full(n, t.shape[1] - 1)
    # status is monotone in alpha (Lemma I): find smallest index with status true at t[idx] (+tiny)
    for _ in range(int(np.ceil(np.log2(t.shape[1]))) + 1):
        mid = (lo + hi) // 2
        al = np.minimum(t[np.arange(n), mid] + 1e-9, 1 - 1e-12)
        st = status(al, bp)
        hi = np.where(st, mid, hi); lo = np.where(st, lo, np.minimum(mid + 1, hi))
    return t[np.arange(n), hi]

t0 = time.time()
# --- Lemma I check: 200 sections, fine alpha grid, monotone 0 -> 1 with at most one jump
G = 4000; grid = np.linspace(0, 1, G, endpoint=False)
viol = 0; jumps = []
for _ in range(200):
    bb = rng.random()
    v = status(grid, np.full(G, bb)).astype(int)
    d = np.diff(v); jumps.append(int(np.abs(d).sum()))
    if (d < 0).any() or np.abs(d).sum() > 1: viol += 1
# --- Var(a) over beta' grid
M = int(sys.argv[3]) if len(sys.argv) > 3 else (20000 if R <= 100 else 8000)
bgrid = np.linspace(0, 1, M, endpoint=False)
a = np.concatenate([a_of_beta(bgrid[i:i + 500]) for i in range(0, M, 500)])
var_a = float(np.abs(np.diff(np.concatenate([a, a[:1]]))).sum())
# --- mean edge length (neighbour distance) at random (alpha, beta'): right neighbour = argmin right slope
def neighbour_dist(alpha, bp):
    a_ = alpha[:, None]; b = bp[:, None]
    hp = np.floor(a_ - kp[None, :] * b + kp[None, :]**2 * gamma); h0 = np.floor(a_)
    sR = (hp - h0) / kp[None, :]
    return kp[np.argmin(sR, axis=1)]
nd = neighbour_dist(rng.random(4000), rng.random(4000))
res = dict(R=R, gamma=gamma, W=W, lemmaI_sections=200, lemmaI_violations=viol, jumps_hist={str(j): jumps.count(j) for j in set(jumps)},
           beta_grid=M, var_a=var_a, var_a_over_R23=var_a / R**(2 / 3), var_a_over_R=var_a / R,
           mean_a=float(a.mean()), mean_length=float(1 - a.mean()), rho_pred=0.692543 * gamma**(1 / 3),
           mean_neighbour_dist=float(nd.mean()), var_a_over_mean_nd=var_a / float(nd.mean()), seconds=time.time() - t0)
print(json.dumps(res))
json.dump(res, open(f"lemmaI_var_R{int(R)}_M{M}.json", "w"))
