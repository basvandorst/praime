# gapH133 step 2: the mean of Phi(alpha, beta'; gamma) over uniform (alpha, beta') against the vertex-law density
# c' gamma^(1/3) (density of vertices per unit x is c' Y^(1/3)/x = c' gamma^(1/3), gamma = Y/x^3, R = 2/sqrt(gamma)).
# Also the effective variation: jumps of Phi along alpha (fixed beta') and along beta' (fixed alpha).
import numpy as np, json, sys
cp = 0.692543094
rng = np.random.default_rng(133)

def phi(alpha, bp, gamma):
    # alpha, bp: arrays (N,), gamma scalar. Returns indicator (N,) that k=0 is a strict vertex of the local lower hull.
    R = 2 / np.sqrt(gamma); W = int(1.5 * R) + 3
    k = np.arange(-W, W + 1, dtype=float)
    H = np.floor(alpha[:, None] - k[None, :] * bp[:, None] + (k * k)[None, :] * gamma)  # (N, 2W+1)
    y0 = H[:, W][:, None]
    left = (y0 - H[:, :W]) / (W - np.arange(W))[None, :]        # slopes from left points to 0: (y0 - y_k)/(0-k)
    right = (H[:, W + 1:] - y0) / (np.arange(1, W + 1))[None, :]  # slopes from 0 to right points
    return (left.max(axis=1) < right.min(axis=1) - 1e-12).astype(float)

out = {}
for gamma in [0.125, 1.95e-3, 3.05e-5, 1.0, 1e-6]:
    N = 200000 if gamma > 1e-3 else (40000 if gamma > 1e-5 else 8000)
    a = rng.random(N); b = rng.random(N)
    m = phi(a, b, gamma).mean()
    R = 2 / np.sqrt(gamma)
    # effective variation: jumps along alpha at 100 random beta' (grid of 4000 alphas), along beta' at 100 random alphas
    G = 4000 if gamma > 1e-5 else 1000
    ja = []; jb = []
    for _ in range(100 if gamma > 1e-5 else 20):
        bb = rng.random(); grid = np.linspace(0, 1, G, endpoint=False)
        v = phi(grid, np.full(G, bb), gamma); ja.append(int(np.abs(np.diff(v)).sum()))
        aa = rng.random()
        v = phi(np.full(G, aa), grid, gamma); jb.append(int(np.abs(np.diff(v)).sum()))
    out[str(gamma)] = dict(gamma=gamma, R=R, N=N, mean_phi=float(m), law=cp * gamma ** (1 / 3),
                           ratio=float(m / (cp * gamma ** (1 / 3))), se=float(np.sqrt(m * (1 - m) / N)),
                           jumps_alpha_mean=float(np.mean(ja)), jumps_alpha_max=int(np.max(ja)),
                           jumps_beta_mean=float(np.mean(jb)), jumps_beta_max=int(np.max(jb)), grid=G)
    print(f"gamma={gamma:g} R={R:.1f}: E Phi={m:.4f} (se {np.sqrt(m*(1-m)/N):.4f})  c'gamma^(1/3)={cp*gamma**(1/3):.4f}  "
          f"ratio={m/(cp*gamma**(1/3)):.3f} | jumps along alpha: mean {np.mean(ja):.1f} max {np.max(ja)}; "
          f"along beta': mean {np.mean(jb):.1f} max {np.max(jb)}  (grid {G})")
json.dump(out, open("step2.json", "w"), indent=1)
