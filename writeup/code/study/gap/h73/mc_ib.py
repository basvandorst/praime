"""Independent MC of I_B = int_0^L lam^(-1/3) E[(N_first-1)^+] dlam, importance sampling lam ~ lam^(-5/6) on (0, L].
Direct line simulation (own code, not the closed forms). Also I_edge and the conditional length distribution (direction-weighted)."""
import numpy as np, json, sys
L = 512.0; n_chunks = int(sys.argv[1]); chunk = int(sys.argv[2]); seed = int(sys.argv[3])
rng = np.random.default_rng(seed)
# density f(lam) = c lam^(-5/6) on (0, L]: CDF ~ lam^(1/6): lam = L * U^6 ; f = (1/6) L^(-1/6) lam^(-5/6)
sumB = 0.0; sumB2 = 0.0; sumE = 0.0; sumE2 = 0.0; kcount = np.zeros(40); N = 0
for _ in range(n_chunks):
    U = rng.random(chunk); lam = L*U**6
    phi = rng.random(chunk); th = rng.random(chunk); s = rng.random(chunk)
    alive = np.ones(chunk, bool); first = np.zeros(chunk); m = 0
    while alive.any():
        idx = np.nonzero(alive)[0]
        W = 2*np.sqrt(2*(m+phi[idx])/lam[idx])
        d = np.abs(((th[idx] + m*s[idx]) % 1.0 + 0.5) % 1.0 - 0.5)
        cnt = np.where(d < W/2, np.floor(W/2 - d) + np.floor(W/2 + d) + 1, 0.0)   # float: W can be 1e40 at tiny lambda, an int cast would overflow
        hit = cnt > 0; first[idx[hit]] = cnt[hit]; alive[idx[hit]] = False; m += 1
    steps = np.maximum(first - 1, 0)
    wgt = lam**(-1/3) / ((1/6)*L**(-1/6)*lam**(-5/6))   # = 6 L^(1/6) lam^(1/2)
    xb = wgt*steps; xe = wgt*(first >= 2)
    sumB += xb.sum(); sumB2 += (xb**2).sum(); sumE += xe.sum(); sumE2 += (xe**2).sum(); N += chunk
    k = np.minimum(steps, 39).astype(int); np.add.at(kcount, k, wgt); print("chunk", _, round(sumB/N, 4), flush=True)
IB = sumB/N; seB = np.sqrt((sumB2/N - IB**2)/N); IE = sumE/N; seE = np.sqrt((sumE2/N - IE**2)/N)
tail = 2*L**(-4/3)
pk = kcount[1:]/kcount[1:].sum()
out = dict(N=N, I_B_le_L=IB, se_B=seB, I_edge_le_L=IE, se_E=seE, tail=tail, I_B=IB+tail, I_edge=IE+tail,
           p_k_first8=[float(v) for v in pk[:8]], mean_k_cond=float((np.arange(1,40)*pk).sum()))
json.dump(out, open(f'mc_ib_{seed}.json','w'), indent=1); print(json.dumps(out, indent=1))
