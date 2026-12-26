# Referee h139, items 1, 2, 4: own implementation of the exact hull test.
# Point k=0 is a strict vertex of the lower hull of (k, h_k), |k|<=W, h_k = floor(alpha + c_k),
# c_k = -k beta + k^2 gamma, iff for all 1<=j,k<=W: k*h_{-j} + j*h_k >= 1  (h_0 = 0 for alpha in [0,1)).
# a(beta) = smallest alpha with the vertex property (binary search; monotonicity = Lemma I, spot-checked here too).
import numpy as np, json, sys, time
R = float(sys.argv[1]); nsec = int(sys.argv[2])
gamma = 4.0 / R**2; W = int(1.5 * R + 3)
kk = np.arange(1, W + 1)
def vertex(alpha, beta):
    hk = np.floor(alpha + kk * kk * gamma - kk * beta)       # k = 1..W
    hm = np.floor(alpha + kk * kk * gamma + kk * beta)       # -k, k = 1..W  (c_{-k} = k beta + k^2 gamma)
    # k*h_{-j} + j*h_k over all pairs (j,k): outer(kk, hm) gives k*h_{-j} with rows k? do explicitly
    M = np.outer(kk, hm) + np.outer(hk, kk)                  # M[k-1, j-1] = k*h_{-j} + h_k * j
    return M.min() >= 1
def a_of(beta):
    lo, hi = 0.0, 1.0 - 1e-15       # vertex at hi? check
    if not vertex(hi, beta): return None
    if vertex(lo, beta): return 0.0
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        if vertex(mid, beta): hi = mid
        else: lo = mid
    return hi
def m_of(beta):
    w = np.mod(kk * beta, 1.0)
    v = kk * kk * gamma + np.minimum(w, 1 - w)
    j = int(v.argmin()); return v[j], kk[j]
rng = np.random.default_rng(147)
betas = np.concatenate([rng.random(nsec // 2), (np.arange(nsec // 2) + 0.37) / (nsec // 2)])
t0 = time.time()
diffs = []; kstar_ok = 0; nmono_bad = 0; maxk3g = 0.0; maxm_over = 0.0; sum_m = 0.0; sum_kmin = 0.0; none = 0
for b in betas:
    a = a_of(b)
    if a is None: none += 1; continue
    m, kmin = m_of(b)
    diffs.append(abs((1 - a) - m))
    maxk3g = max(maxk3g, kmin**3 * gamma); maxm_over = max(maxm_over, m / gamma**(1/3))
    sum_m += m; sum_kmin += kmin
    # deciding offset: slope of a in beta by a tiny symmetric difference, compared with kmin
    e = 1e-7
    a1 = a_of(b + e); a0 = a_of(b - e)
    if a1 is not None and a0 is not None:
        slope = (a1 - a0) / (2 * e)
        if abs(abs(slope) - kmin) < 0.5: kstar_ok += 1
    # monotonicity spot check: 6 random alphas
    als = np.sort(rng.random(6)); st = [vertex(x, b) for x in als]
    if any(st[i] and not st[i + 1] for i in range(5)): nmono_bad += 1
n = len(diffs)
res = dict(R=R, gamma=gamma, W=W, n=n, none=none, max_abs_diff=float(max(diffs)), mean_abs_diff=float(np.mean(diffs)),
           kstar_eq_kmin=kstar_ok, mono_violations=nmono_bad, max_kmin3_gamma=float(maxk3g), bound_3_2=1.5,
           max_m_over_g13=float(maxm_over), bound_1_3104=(1.5)**(2/3), mean_m_over_g13=float(sum_m / n / gamma**(1/3)),
           mean_kmin_g13=float(sum_kmin / n * gamma**(1/3)), seconds=time.time() - t0)
print(json.dumps(res)); json.dump(res, open(f'ref_formula_R{int(R)}.json', 'w'))
