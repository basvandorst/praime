# Referee h159 (fork H164): own recomputation of the Farey inclusion-exclusion measures,
# the depth bound, the overlap determinant, the Lemma 3 maximum, and the pair L^1 constant.
import numpy as np, json, math, sys
from math import gcd

def totients(n):
    phi = np.arange(n + 1)
    for p in range(2, n + 1):
        if phi[p] == p:
            phi[p::p] -= phi[p::p] // p
    return phi

out = {}
for gamma, M in [(1e-6, 2_000_000), (1e-8, 1_000_000)]:
    g13 = gamma ** (1 / 3)
    T0 = 1.5 ** (2 / 3) * g13
    K0 = math.sqrt(T0 / gamma)
    rng = np.random.default_rng(7)
    b = (np.arange(M) + rng.random(M)) / M          # jittered grid, own seed
    # keep all primitive values below T0 per point (depth <= 3 expected; store up to 5)
    vals = np.full((5, M), np.inf)
    kk_ = np.zeros((5, M), np.int64); jj_ = np.zeros((5, M), np.int64)
    cnt = np.zeros(M, np.int64)
    kmax = int(math.floor(K0)) + 1
    for k in range(1, kmax + 1):
        k2g = k * k * gamma
        if k2g >= T0:
            break
        kb = k * b
        j = np.rint(kb).astype(np.int64)
        m = k2g + np.abs(kb - j)
        prim = (m < T0) & (np.gcd(j, k) == 1)
        idx = np.nonzero(prim)[0]
        slot = cnt[idx]
        over = slot >= 5
        if over.any():
            raise SystemExit("depth > 5 found")
        vals[slot, idx] = m[idx]; kk_[slot, idx] = k; jj_[slot, idx] = j[idx]
        cnt[idx] += 1
    maxdepth = int(cnt.max())
    vs = np.sort(vals, axis=0)
    f = np.where(np.isfinite(vs), T0 - vs, 0.0)       # (T0 - m_(i))_+
    N = cnt.astype(float)
    union = f[0].mean()
    singles = f.sum(axis=0).mean()
    # int C(N,2) dt = sum over pairs of (T0 - max(m_i, m_j)) = (T0-m2) + 2 (T0-m3) for depth<=3 ; general:
    # pairs integral = sum_i (i-1) * (T0 - m_(i)) (i = 1-based rank), triples = sum_i C(i-1,2)(T0 - m_(i))
    ranks = np.arange(1, 6)[:, None]
    pairs = ((ranks - 1) * f).sum(axis=0).mean()
    triples = (((ranks - 1) * (ranks - 2) / 2) * f).sum(axis=0).mean()
    rho = T0 - union
    phi = totients(kmax + 1)
    s_ex = sum((phi[k] / k) * (T0 - k * k * gamma) ** 2 for k in range(1, kmax + 1) if k * k * gamma < T0)
    limit = (6 / math.pi ** 2) * (8 / 15) * 1.5 ** (5 / 3)
    # overlap determinants and k+k' for depth>=2 points
    pm = cnt >= 2
    k1, k2 = kk_[0, pm], kk_[1, pm]; j1, j2 = jj_[0, pm], jj_[1, pm]
    det = np.abs(k1 * j2 - k2 * j1)
    dets = {int(d): int(c) for d, c in zip(*np.unique(det, return_counts=True))}
    ksum_min = int((k1 + k2).min()) if pm.any() else None
    res = dict(gamma=gamma, M=M, T0_over_g13=T0 / g13, K0_over_ginv13=K0 * g13,
               rho=rho / g13, union=union / g13, singles=singles / g13, singles_exact=s_ex / g13,
               singles_limit=limit, pairs=pairs / g13, triples=triples / g13,
               identity_residual=float(np.abs(f.sum(0) - ((ranks - 1) * f).sum(0) + (((ranks - 1) * (ranks - 2) / 2) * f).sum(0) - f[0]).max()),
               max_depth=maxdepth, frac_depth2=float((cnt >= 2).mean()), frac_depth3=float((cnt >= 3).mean()),
               dets=dets, min_ksum=ksum_min, inv_T0_over_ginv13=g13 / T0, c_prime=0.6925430942,
               pairs_minus_triples=(pairs - triples) / g13, singles_minus_union=(singles - union) / g13)
    print(json.dumps(res, indent=1)); sys.stdout.flush()
    out[str(gamma)] = res

# Lemma 3 maximum: sup over 0 < a, b <= K0 (units gamma^(1/3)) of (a+b)(T0 - ab)
c = 1.5 ** (2 / 3); A = 1.5 ** (1 / 3)
a = np.linspace(1e-6, A, 4001); B = a[:, None]
val = (a[None, :] + B) * (c - a[None, :] * B)
val[(a[None, :] * B) >= c] = -1
i = np.unravel_index(val.argmax(), val.shape)
out['lemma3'] = dict(sup=float(val.max()), at=(float(B[i[0], 0]), float(a[i[1]])),
                     interior_critical=2 * math.sqrt(c / 3) * (c - c / 3), K0T0=A * c)
print(json.dumps(out['lemma3'], indent=1))

# Pair L^1 constant via Cauchy-Schwarz with the correct box: |r| <= 5/delta, |R| <= 4 K0/delta, delta = eps rho
# |B| = (10/delta)(8 K0/delta) ; ||P||_2^2 <= 2*3*pairs ; L1 <= sqrt(|B| ||P||^2) in units: K0/eps
rho = 0.6925430942; K0 = 1.5 ** (1 / 3)   # units gamma^(1/3) and gamma^(-1/3)
pairs_g = out['1e-06']['pairs']
box_const = 80 * K0 / rho ** 2            # |B| = box_const * K0^3 / eps^2  ... careful: K0/(eps rho)^2 = K0 K0^2/(rho K0)^2
L1_const = math.sqrt(80 * K0 * 6 * pairs_g) / (rho * K0) * K0  # sqrt(|B| * 6 pairs) ; |B| = 80 K0/(eps^2 rho^2)
# L1 <= sqrt(80 K0 * 6 pairs_g) / (eps rho) in units gamma: express as (const) K0 / eps using rho = 0.79/K0 (rho K0 = 0.7906)
L1_over_K0eps = math.sqrt(80 * K0 * 6 * pairs_g) / (rho * K0)
out['pairL1'] = dict(box_over_K0_eps2_rho2=80, L2sq_bound_over_g13=6 * pairs_g, rhoK0=rho * K0,
                     L1_const_times_K0_over_eps=L1_over_K0eps, fork_value=0.9)
print(json.dumps(out['pairL1'], indent=1))
json.dump(out, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH164/ref_farey.json', 'w'), indent=1)
