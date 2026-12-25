# gapH101 (loop 696): the mixed near-resonant pairs (k = (0,1)) at Y = 1e12 organised by the integer
#   M(v, w) = a^2 p' q' - a'^2 p'' q   (a = pbar'_v, a' = pbar'_w; xi_v = 2 a sqrt(p'/q)),
# so that xi_v - xi_w = 2 M / (q q' (a sqrt(sigma_v) + a' sqrt(sigma_w))) exactly.
# Reports: distribution of |M| over the pairs within 1/H; the share of the pairs and of the trivial bound sum |c_v c_w|
# carried by |M| <= M0; the bilinear form B = sum c_v conj(c_w) e(R (xi_v - xi_w)) w_Fejer over all pairs and over small-M pairs,
# at 16 values of R in [R0, R0 + H]; square-root scales.  Exact c_hat_v(0,1) on a 48x48 grid (h64 indicator).
import sys, json, math, numpy as np
from math import gcd
Y = float(sys.argv[1]); Hs = [float(x) for x in sys.argv[2].split(',')]
R0 = math.sqrt(Y); T = Y ** (1 / 6); smax = Y ** 0.18
n_lo = (0.3 * R0 / 2) ** (2 / 3); n_hi = (6 * R0 / 2) ** (2 / 3)
qs, ps = [], []
for q in range(2, int(math.sqrt(n_hi)) + 2):
    for p in range(max(q, int(n_lo // q)), int(min(q * smax, n_hi / q)) + 2):
        n = q * p
        if p < q or p >= q * smax or n < n_lo or n > n_hi or gcd(q, p) != 1: continue
        qs.append(q); ps.append(p)
q = np.array(qs, dtype=np.int64); p = np.array(ps, dtype=np.int64); n = q * p; D = len(q)
a = np.array([pow(int(pp), -1, int(qq)) for qq, pp in zip(q, p)], dtype=np.int64)
sig = p / q; xi = 2 * a * np.sqrt(sig); lam = 2 * n.astype(float) ** 1.5 / R0; s = a / q
NG = 48
phi = (np.arange(NG) + 0.5) / NG; PHI, THT = np.meshgrid(phi, phi, indexing="ij")
def indicator(l, sv):
    first = np.zeros_like(PHI, bool); edge = np.zeros_like(PHI, bool)
    for m in range(int(l / 4 + 6) + 1):
        W = 2 * np.sqrt(2 * (m + PHI) / l); d = np.abs(((THT + m * sv) + 0.5) % 1.0 - 0.5)
        ne = d < W / 2; two = (1 - d) < W / 2
        edge |= ne & ~first & two; first |= ne
        if first.all(): break
    return edge.astype(float)
ph01 = np.exp(-2j * np.pi * THT)
c = np.empty(D, complex)
for i in range(D):
    c[i] = (indicator(lam[i], s[i]) * ph01).mean()
diag = float(np.sum(np.abs(c) ** 2))
out = dict(Y=Y, D=D, T=T, diag=diag, by_H={})
o = np.argsort(xi); x = xi[o]
for H in Hs:
    eps = 1.0 / H
    lo = np.searchsorted(x, x - eps); hi = np.searchsorted(x, x + eps, 'right')
    I = []; J = []
    for i in range(D):
        for k in range(i + 1, hi[i]):
            I.append(o[i]); J.append(o[k])
    I = np.array(I, dtype=np.int64); J = np.array(J, dtype=np.int64); npairs = len(I)
    M = a[I] ** 2 * p[I] * q[J] - a[J] ** 2 * p[J] * q[I]
    dxi = xi[I] - xi[J]
    dxi_from_M = 2 * M / (q[I] * q[J] * (a[I] * np.sqrt(sig[I]) + a[J] * np.sqrt(sig[J])))
    ident_err = float(np.max(np.abs(dxi - dxi_from_M)))
    w = np.maximum(0.0, 1 - H * np.abs(dxi)); t = c[I] * np.conj(c[J]) * w
    Rs = R0 + np.linspace(0, H, 16, endpoint=False)
    B = np.array([2 * np.sum((t * np.exp(2j * np.pi * Rr * dxi)).real) for Rr in Rs])
    Babs = float(2 * np.sum(np.abs(t)))
    absM = np.abs(M)
    hist = {str(m0): int(np.sum(absM <= m0)) for m0 in [0, 1, 2, 4, 10, 100, 1000]}
    small = absM <= 4
    Bs = np.array([2 * np.sum((t[small] * np.exp(2j * np.pi * Rr * dxi[small])).real) for Rr in Rs])
    Babs_s = float(2 * np.sum(np.abs(t[small])))
    # same-a Farey-neighbour family: a = a', |p' q' - p'' q| = 1
    fam = (a[I] == a[J]) & (np.abs(p[I] * q[J] - p[J] * q[I]) == 1)
    res = dict(H=H, pairs=npairs, threshold_TH_D=T / H * D, pairs_over_threshold=npairs / (T / H * D), identity_max_err=ident_err,
               absM_cumulative=hist, absM_median=float(np.median(absM)),
               share_pairs_M_le_4=float(small.mean()), share_Babs_M_le_4=Babs_s / Babs,
               same_a_farey_pairs=int(fam.sum()),
               B_all_mean=float(B.mean()), B_all_rms=float(np.sqrt(np.mean(B ** 2))), B_all_max=float(np.max(np.abs(B))), Babs_all=Babs,
               sqrt_scale_all=float(np.sqrt(np.sum(np.abs(t) ** 2)) * 2),
               B_smallM_mean=float(Bs.mean()), B_smallM_rms=float(np.sqrt(np.mean(Bs ** 2))), Babs_smallM=Babs_s,
               sqrt_scale_smallM=float(np.sqrt(np.sum(np.abs(t[small]) ** 2)) * 2))
    out['by_H'][str(H)] = res
    print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()}))
json.dump(out, open(f'mixed_families_{int(Y)}.json', 'w'), indent=1)
print(json.dumps(dict(D=D, diag=diag, T=T)))
