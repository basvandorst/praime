# gapH137 (loops 891-896): per-edge table of the band hull, the edge-length identity, k_max(lambda), running sums.
# Band: locator band z = round(Y^(1/3)) < x <= A = isqrt(Y). Edge e between consecutive hull vertices: direction (q, -p'),
# steps K = gcd(dx, dy) (lattice length; number of lattice points = K + 1), x-length ell = q K, x_mid, n = q p',
# lambda = 2 n^1.5 / sqrt(Y+1), kappa = c' Y^(1/3) q / x_mid, w = 1 - kappa K.
import math, sys, json, numpy as np
from math import gcd, isqrt
CP = 0.692543094

def hull(Y, z=None, A=None):
    if z is None: z = int(round(Y ** (1 / 3)))
    if A is None: A = isqrt(Y)
    a = np.arange(z + 1, A + 1, dtype=np.int64); b = Y // a + 1
    H = []
    for p in zip(a.tolist(), b.tolist()):
        while len(H) >= 2:
            o, q = H[-2], H[-1]
            if (q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) <= 0: H.pop()
            else: break
        H.append(p)
    return H, z, A

def edge_table(Y, z=None, A=None):
    H, z, A = hull(Y, z, A)
    Y13 = Y ** (1 / 3); rows = []
    for i in range(len(H) - 1):
        dx = H[i + 1][0] - H[i][0]; dy = H[i][1] - H[i + 1][1]; g = gcd(dx, dy)
        q, p = dx // g, dy // g; K = g; xm = 0.5 * (H[i][0] + H[i + 1][0]); n = q * p
        lam = 2 * n ** 1.5 / math.sqrt(Y + 1); kap = CP * Y13 * q / xm
        rows.append((xm, q, p, K, n, lam, kap, 1 - kap * K, dx))
    return H, z, A, np.array(rows)

def report(Y):
    H, z, A, R = edge_table(Y)
    V = len(H); mu = CP * Y ** (1 / 3) * math.log(A / z)
    xm, q, p, K, n, lam, kap, w, dx = R.T
    C = CP * Y ** (1 / 3) * np.sum(dx / xm)          # control variate sum_e ell_e / <ell>_law(x_e)
    # exact Riemann-sum check: sum ell/x_mid vs ln(A/z) (mid-point rule)
    out = dict(Y=Y, z=z, A=A, V=V, mu=mu, V_minus_mu=V - mu, sum_w=float(w.sum()), C_minus_mu=float(C - mu),
               n_edges=len(R), ell_over_x_sum=float(np.sum(dx / xm)), lnAz=math.log(A / z))
    # K distribution
    Ks = {int(k): int((K == k).sum()) for k in range(1, 4)}; Ks['4+'] = int((K >= 4).sum())
    out['K_shares'] = {k: v / len(R) for k, v in Ks.items()}
    out['K_max'] = int(K.max())
    # k_max(lambda) bound: K <= floor(sqrt(1 + 8/lam + ((lam/8 + 1)/n)^2))  (derived in NOTE.md)
    d1 = lam / 8 + 1
    bound = np.floor(np.sqrt(8 * d1 / lam + (d1 / n) ** 2) + 1e-12)
    out['kmax_violations'] = int((K > bound).sum())
    out['kmax_max_ratio'] = float(np.max(K / np.sqrt(1 + 8 / lam)))
    # mean w by lambda decile
    order = np.argsort(lam); dec = np.array_split(order, 10)
    out['w_by_lambda_decile'] = [dict(lam_lo=float(lam[d].min()), lam_hi=float(lam[d].max()), mean_w=float(w[d].mean()),
                                      sum_w=float(w[d].sum()), mean_K=float(K[d].mean()), n=len(d)) for d in dec]
    # running sum of w along the band, 10 bins equal in ln x
    edges_ln = np.linspace(math.log(z), math.log(A), 11)
    bins = np.digitize(np.log(xm), edges_ln) - 1; bins = np.clip(bins, 0, 9)
    out['w_by_x_bin'] = [dict(x_lo=float(math.exp(edges_ln[b])), x_hi=float(math.exp(edges_ln[b + 1])), sum_w=float(w[bins == b].sum()),
                              n_edges=int((bins == b).sum()), law_count=float(CP * Y ** (1 / 3) * (edges_ln[b + 1] - edges_ln[b]))) for b in range(10)]
    # burstiness: sd of the per-bin sums at 50 bins vs sqrt(count) scale
    edges50 = np.linspace(math.log(z), math.log(A), 51); b50 = np.clip(np.digitize(np.log(xm), edges50) - 1, 0, 49)
    s50 = np.array([w[b50 == b].sum() for b in range(50)]); c50 = np.array([(b50 == b).sum() for b in range(50)])
    out['bins50_sd_sum_w'] = float(s50.std()); out['bins50_mean_count'] = float(c50.mean())
    out['bins50_sd_over_sqrt_count'] = float(s50.std() / math.sqrt(c50.mean()))
    # lambda <= 8 share of edges and of |w|
    out['share_edges_lam_le_8'] = float((lam <= 8).mean()); out['sum_w_lam_le_8'] = float(w[lam <= 8].sum())
    out['sum_w_lam_gt_8'] = float(w[lam > 8].sum())
    # n-split: edges with n <= n0 = Y^(1/3 - 0.05)
    n0 = Y ** (1 / 3 - 0.05); out['n0'] = n0; out['edges_n_le_n0'] = int((n <= n0).sum()); out['bound_0.4775_n0'] = 0.4775 * n0
    out['sum_w_n_le_n0'] = float(w[n <= n0].sum())
    return out

if __name__ == '__main__':
    res = {}
    for Y in [10 ** 8 + 7, 10 ** 9 + 7]:
        r = report(Y); res[str(Y)] = r
        print(f"Y={Y} z={r['z']} A={r['A']} V={r['V']} mu={r['mu']:.2f} V-mu={r['V_minus_mu']:.2f} sum_w={r['sum_w']:.2f} C-mu={r['C_minus_mu']:.3f}")
        print(f"  sum ell/x_mid = {r['ell_over_x_sum']:.6f} vs ln(A/z) = {r['lnAz']:.6f}")
        print(f"  K shares {r['K_shares']} K_max {r['K_max']} kmax violations {r['kmax_violations']} max K/sqrt(1+8/lam) {r['kmax_max_ratio']:.3f}")
        print(f"  lambda<=8: share {r['share_edges_lam_le_8']:.3f} sum_w {r['sum_w_lam_le_8']:.2f}; lambda>8 sum_w {r['sum_w_lam_gt_8']:.2f}")
        print(f"  n<=n0={r['n0']:.0f}: edges {r['edges_n_le_n0']} (bound {r['bound_0.4775_n0']:.0f}) sum_w {r['sum_w_n_le_n0']:.2f}")
        for d in r['w_by_lambda_decile']: print(f"   lam [{d['lam_lo']:.2f},{d['lam_hi']:.2f}] mean_w {d['mean_w']:+.3f} sum_w {d['sum_w']:+.2f} mean_K {d['mean_K']:.2f}")
        for b in r['w_by_x_bin']: print(f"   x [{b['x_lo']:.0f},{b['x_hi']:.0f}] edges {b['n_edges']} law {b['law_count']:.1f} sum_w {b['sum_w']:+.2f}")
        print(f"  50 bins: sd of bin sums {r['bins50_sd_sum_w']:.2f}, mean count {r['bins50_mean_count']:.1f}, sd/sqrt(count) {r['bins50_sd_over_sqrt_count']:.3f}")
    # identity O(1) test
    rng = np.random.default_rng(137)
    for Y0, nY in [(10 ** 8, 20), (10 ** 10, 3)]:
        Ys = Y0 + rng.integers(0, int(20 * math.sqrt(Y0)), nY)
        z = int(round(Y0 ** (1 / 3))); A = isqrt(Y0); vals = []; Vs = []
        for Y in Ys:
            H, _, _, R = edge_table(int(Y), z, A); xm, dx = R[:, 0], R[:, 8]
            C = CP * Y0 ** (1 / 3) * np.sum(dx / xm); mu = CP * Y0 ** (1 / 3) * math.log(A / z)
            vals.append(C - mu); Vs.append(len(H) - mu)
        vals = np.array(vals); Vs = np.array(Vs)
        res[f'identity_{Y0}'] = dict(C_minus_mu=vals.tolist(), V_minus_mu=Vs.tolist(), mean=float(vals.mean()), sd=float(vals.std(ddof=1)) if nY > 1 else None)
        print(f"identity at {Y0}: C-mu mean {vals.mean():.3f} sd {vals.std(ddof=1) if nY>1 else float('nan'):.3f} (|C-mu| max {np.abs(vals).max():.3f}); V-mu sd {Vs.std(ddof=1) if nY>1 else float('nan'):.2f}")
    json.dump(res, open('edges.json', 'w'), indent=1)
