"""Independent Monte Carlo of the exact edge indicator (direct simulation of lines, as model2.py but new code),
importance-sampled in lambda with density ∝ lambda^(-1/3) on [0, L]: I = L^(2/3) * (3/2) * E[1_edge]."""
import numpy as np, sys, json, time
N = int(sys.argv[1]) if len(sys.argv) > 1 else 10_000_000
L = float(sys.argv[2]) if len(sys.argv) > 2 else 512.0
chunks = int(sys.argv[3]) if len(sys.argv) > 3 else 5
rng = np.random.default_rng(12345)
hits = 0; tot = 0; two = 0; edges = 0; t0 = time.time()
for c in range(chunks):
    lam = L * rng.random(N) ** 1.5; phi = rng.random(N); th0 = rng.random(N); s = rng.random(N)
    alive = np.arange(N); m = 0
    while alive.size:
        W = 2 * np.sqrt(2 * (m + phi[alive]) / lam[alive]); th = (th0[alive] + m * s[alive]) % 1.0
        d = np.minimum(th, 1 - th)
        ge1 = d < W / 2; ge2 = (1 - d) < W / 2
        hits += int(np.count_nonzero(ge2)); edges += int(np.count_nonzero(ge2))
        # points per edge exactly 2 iff 3rd nearest (1+d) >= W/2
        two += int(np.count_nonzero(ge2 & ((1 + d) >= W / 2)))
        alive = alive[~ge1]; m += 1
    tot += N
    I = L ** (2 / 3) * 1.5 * hits / tot
    p = hits / tot; se = L ** (2 / 3) * 1.5 * np.sqrt(p * (1 - p) / tot)
    print(f"chunk {c}: I={I:.6f} +- {se:.6f}  frac2={two/edges:.5f}  t={time.time()-t0:.0f}s", flush=True)
json.dump(dict(N=tot, L=L, I=I, se=se, Cv=2 * I / np.pi ** 2, four_I_over_pi=4 * I / np.pi, frac2=two / edges), open(f"mc_I_{tot}.json", "w"), indent=1)
