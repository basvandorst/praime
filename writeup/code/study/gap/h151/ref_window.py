# gapH151 referee: own window measurement of the model R (tables read-only), several seeds, grouped by n and by squarefree class;
# plus the predicted cross-class residual from relative sweeps.
import sys, math, json, numpy as np
Y0 = int(float(sys.argv[1])); H = float(sys.argv[2]); nY = int(sys.argv[3]); seeds = [int(s) for s in sys.argv[4].split(",")]
BETA = 0.41; NPHI = 50
d = np.load(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH144/tables_{Y0}.npz")
Nn, F, M, kap = (d[k] for k in ("Nn","F","M","kap"))
T = Y0 ** (1/6); ell = (0.5 - BETA) * math.log(Y0)
G = F - kap[:, None] * M; G = G - G.mean(1, keepdims=True)
un, inv = np.unique(Nn, return_inverse=True)
def sqf(n):
    s = 1; m = n; p = 2
    while p * p <= m:
        e = 0
        while m % p == 0: m //= p; e += 1
        if e % 2: s *= p
        p += 1
    return s * m
sf = np.array([sqf(int(n)) for n in un]); us, cinv = np.unique(sf, return_inverse=True)
lam_n = 2 * un.astype(float) ** 1.5 / math.sqrt(Y0 + 1)
ar = np.arange(len(Nn))
def evalR(Y):
    phi = (-2 * np.sqrt(Nn.astype(float) * (Y + 1))) % 1.0
    g = phi * NPHI - 0.5; i0 = np.floor(g).astype(int); w = g - i0
    gv = G[ar, i0 % NPHI] * (1 - w) + G[ar, (i0 + 1) % NPHI] * w
    return np.bincount(inv, weights=gv, minlength=len(un))
HY = int(2 * math.sqrt(Y0) * H)
out = []
for seed in seeds:
    rng = np.random.default_rng(seed); Ys = np.sort(Y0 + rng.integers(0, HY, nY))
    Sn = np.array([evalR(int(Y)) for Y in Ys])
    Sc = np.zeros((nY, len(us)))
    for j in range(len(us)): Sc[:, j] = Sn[:, cinv == j].sum(1)
    R = Sn.sum(1); vt = R.var(ddof=1); dn_ = Sn.var(0, ddof=1).sum(); dc = Sc.var(0, ddof=1).sum()
    v05 = Sn[:, lam_n < 0.5].sum(1).var(ddof=1)
    out.append(dict(seed=seed, var=vt, diag_n=dn_, diag_c=dc, resid=vt-dc, v05=v05))
    print(f"Y0={Y0:.0e} H={H:g} nY={nY} seed={seed}: Var R={vt:.2f} /(T^2 ell^2)={vt/(T*ell)**2:.4f}; same-n diag={dn_:.2f} ({dn_/(T*ell)**2:.4f}); same-class diag={dc:.2f}; residual={vt-dc:.2f} ({(vt-dc)/vt:+.3f}); lam<0.5 share {v05/vt:.3f}")
r = np.array([o['resid']/o['var'] for o in out]); print(f"residual fraction over seeds: mean {r.mean():+.4f} sd {r.std(ddof=1) if len(r)>1 else 0:.4f}")
# expected sampling noise of the cross term: for independent classes the estimate of sum_{j!=k} Cov has sd ~ sqrt(2/nY) * sqrt(sum_j sum_k Var_j Var_k) = sqrt(2/nY) * sum_j Var_j
print(f"sampling-noise scale of the residual (independent classes): sqrt(2/nY) = {math.sqrt(2/nY):.4f} of the class-diagonal")
# relative sweeps: pairs of classes (s, s') weighted by sqrt(Var_j Var_k): fraction of weight with sweep 2H|sqrt n - sqrt n'| < 1 cycle for the strongest members
Vj = np.array([o for o in np.zeros(len(us))])
json.dump(out, open(f"window_{Y0}_H{H:g}.json","w"))
