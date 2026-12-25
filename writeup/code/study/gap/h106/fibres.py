# gapH106 (loops 721-724): mixed near-resonant pairs (k=(0,1)) at Y organised by the quadric integer M.
# (i) size bookkeeping of the same-inverse Farey family against diagonal and threshold;
# (ii) fibre structure: #pairs per |M|, phase size R*Delta xi per fibre;
# (iii) smooth structure inside a fibre: for fixed (q,q',a,a') the fibre is a union of arithmetic progressions in
#       (p',p'') (a^2 j - a'^2 j' = L); count progression lengths present in the band;
# (iv) fibre sums S_M = sum c_v conj(c_w) e(R dxi) K(H dxi) vs sqrt scale, per |M| bin, at 16 R values;
# (v) direct cell test of the phase form: sum_c |A_c|^2 for cells of length 1/H vs diag and (T/H) diag.
import sys, json, math, numpy as np
from math import gcd
from collections import defaultdict
Y = float(sys.argv[1]); H = float(sys.argv[2])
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
out = dict(Y=Y, H=H, D=D, T=T, diag=diag, threshold_TH_diag=T / H * diag, threshold_TH_D=T / H * D)
# pairs within 1/H
o = np.argsort(xi); x = xi[o]; eps = 1.0 / H
hi = np.searchsorted(x, x + eps, 'right')
I = []; J = []
for i in range(D):
    for k in range(i + 1, hi[i]):
        I.append(o[i]); J.append(o[k])
I = np.array(I, dtype=np.int64); J = np.array(J, dtype=np.int64); npairs = len(I)
M = a[I] ** 2 * p[I] * q[J] - a[J] ** 2 * p[J] * q[I]
dxi = xi[I] - xi[J]; absM = np.abs(M)
w = np.maximum(0.0, 1 - H * np.abs(dxi)); t = c[I] * np.conj(c[J]) * w
Rs = R0 + np.linspace(0, H, 16, endpoint=False)
# (i) family bookkeeping
fam = (a[I] == a[J]) & (np.abs(p[I] * q[J] - p[J] * q[I]) == 1)
fam1 = fam & (a[I] == 1)
partners = np.bincount(np.concatenate([I[fam], J[fam]]), minlength=D)
out['family'] = dict(pairs=int(fam.sum()), pairs_a_eq_1=int(fam1.sum()), pairs_over_D=float(fam.sum() / D),
                     trivial=float(2 * np.sum(np.abs(t[fam]))), trivial_over_diag=float(2 * np.sum(np.abs(t[fam])) / diag),
                     trivial_over_threshold=float(2 * np.sum(np.abs(t[fam])) / (T / H * diag)),
                     max_partners_per_direction=int(partners.max()), mean_partners=float(partners.mean()),
                     all_pairs_trivial=float(2 * np.sum(np.abs(t))), all_pairs_trivial_over_threshold=float(2 * np.sum(np.abs(t)) / (T / H * diag)))
# (ii) fibres
Mvals, counts = np.unique(absM, return_counts=True)
out['fibres'] = dict(n_pairs=npairs, distinct_absM=int(len(Mvals)), absM_max=int(absM.max()), absM_median=float(np.median(absM)),
                     count_absM_le=[[int(m0), int(np.sum(absM <= m0))] for m0 in [0, 1, 2, 4, 10, 30, 100, 300, 1000, 3000, 10000]],
                     top_fibres=[[int(m), int(cnt)] for m, cnt in sorted(zip(Mvals, counts), key=lambda z: -z[1])[:12]],
                     phase_R_dxi_quantiles=[float(v) for v in np.quantile(R0 * np.abs(dxi), [0.1, 0.5, 0.9])],
                     qq_quantiles=[float(v) for v in np.quantile(q[I] * q[J], [0.1, 0.5, 0.9])],
                     a_quantiles=[float(v) for v in np.quantile(np.minimum(a[I], a[J]), [0.1, 0.5, 0.9])])
# (iii) progressions inside fibres: key (q,q',a,a',M); p' and p'' then satisfy a^2 j - a'^2 j' = L; members of one key
#       with the same M form the progression. Count sizes.
key = defaultdict(int)
for i in range(npairs):
    key[(int(q[I[i]]), int(q[J[i]]), int(a[I[i]]), int(a[J[i]]), int(M[i]))] += 1
sizes = np.array(list(key.values()))
out['progressions'] = dict(keys=int(len(sizes)), size_hist={str(k): int(np.sum(sizes == k)) for k in range(1, 6)}, size_ge6=int(np.sum(sizes >= 6)),
                           pairs_in_singletons=int(np.sum(sizes == 1)), share_pairs_in_singletons=float(np.sum(sizes == 1) / npairs),
                           max_size=int(sizes.max()))
# also the coarser key (q, q', M): how many pairs share (q,q',M)
key2 = defaultdict(int)
for i in range(npairs):
    key2[(int(q[I[i]]), int(q[J[i]]), int(M[i]))] += 1
s2 = np.array(list(key2.values()))
out['progressions']['coarse_qqM_keys'] = int(len(s2)); out['progressions']['coarse_share_singletons'] = float(np.sum(s2 == 1) / npairs); out['progressions']['coarse_max'] = int(s2.max())
# (iv) fibre sums per |M| bin at 16 R: compare rms over R of S_bin with sqrt scale and trivial
bins = [(0, 0), (1, 1), (2, 4), (5, 10), (11, 30), (31, 100), (101, 300), (301, 1000), (1001, 10 ** 9)]
fs = []
for lo_, hi_ in bins:
    sel = (absM >= lo_) & (absM <= hi_)
    if sel.sum() == 0: fs.append(dict(bin=[lo_, hi_], pairs=0)); continue
    S = np.array([2 * np.sum((t[sel] * np.exp(2j * np.pi * Rr * dxi[sel])).real) for Rr in Rs])
    fs.append(dict(bin=[lo_, hi_], pairs=int(sel.sum()), S_mean=float(S.mean()), S_rms=float(np.sqrt(np.mean(S ** 2))),
                   trivial=float(2 * np.sum(np.abs(t[sel]))), sqrt_scale=float(2 * np.sqrt(np.sum(np.abs(t[sel]) ** 2))),
                   mean_phase_turns=float(np.mean(R0 * np.abs(dxi[sel])))))
out['fibre_sums'] = fs
# equidistribution of the phase R*dxi mod 1 within fibres: |sum e(R dxi)|/sqrt(N) per |M| bin, unweighted
eq = []
for lo_, hi_ in bins:
    sel = (absM >= lo_) & (absM <= hi_); N = int(sel.sum())
    if N < 10: continue
    z = np.array([abs(np.sum(np.exp(2j * np.pi * Rr * dxi[sel]))) / math.sqrt(N) for Rr in Rs])
    eq.append(dict(bin=[lo_, hi_], N=N, weyl_over_sqrtN_mean=float(z.mean()), weyl_over_sqrtN_max=float(z.max())))
out['fibre_weyl'] = eq
# (v) direct cell test: cells of length 1/H over the frequency range; sum_c |A_c|^2 at 16 R
cell = np.floor(xi * H).astype(np.int64)
tot = []
for Rr in Rs:
    ph = c * np.exp(2j * np.pi * Rr * xi)
    acc = defaultdict(complex)
    for i in range(D): acc[int(cell[i])] += ph[i]
    tot.append(float(sum(abs(v) ** 2 for v in acc.values())))
tot = np.array(tot)
out['cell_sum'] = dict(cells=int(len(np.unique(cell))), sum_Ac2_mean=float(tot.mean()), sum_Ac2_rms_fluct=float(tot.std()), diag=diag,
                       ratio_to_diag=float(tot.mean() / diag), threshold_TH_diag=T / H * diag, directions_per_cell_mean=float(D / len(np.unique(cell))))
json.dump(out, open(f'fibres_{int(Y)}_{int(H)}.json', 'w'), indent=1)
print(json.dumps(out, indent=1))
