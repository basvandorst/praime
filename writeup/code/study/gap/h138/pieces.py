# gapH138: exact threshold a(beta') of the one-interval theorem, binding index, piece count P', binding-offset distribution.
# Model (h133/h134): heights y_k = floor(alpha + c_k), c_k = -k beta' + k^2 gamma, |k| <= W, gamma = 4/R^2, W = int(1.5 R) + 3.
# a(beta') = smallest alpha in [0,1) with 0 a strict vertex of the lower hull; a = 0 (always), a = 1 (never), or a = alpha_k* (binding k*).
import numpy as np, sys, json, time
R = float(sys.argv[1]); G = int(sys.argv[2]); B = int(sys.argv[3]) if len(sys.argv) > 3 else 500
gamma = 4.0 / R**2; W = int(1.5 * R) + 3
ks = np.concatenate([np.arange(-W, 0), np.arange(1, W + 1)]).astype(np.float64)
M = ks.size
neg = ks < 0; pos = ~neg
invk = 1.0 / np.abs(ks)
def cond(y):
    # vertex iff min_{j>0} y_j/j > max_{i<0} (-y_i)/|i|
    left = np.max((-y[:, neg]) * invk[neg], axis=1)
    right = np.min(y[:, pos] * invk[pos], axis=1)
    return right > left
t0 = time.time()
bps = (np.arange(G) + 0.5) / G
a_all = np.empty(G); k_all = np.zeros(G, dtype=np.int64)  # k = 0: always; k = 10**9: never
for s in range(0, G, B):
    bp = bps[s:s+B][:, None]
    c = -ks[None, :] * bp + ks[None, :]**2 * gamma
    fl = np.floor(c); frac = c - fl
    ak = 1.0 - frac; ak[frac == 0] = 1.0  # jump at alpha = 1 means never (within [0,1))
    order = np.argsort(ak, axis=1); srt = np.take_along_axis(ak, order, axis=1)
    n = bp.shape[0]
    # condition at alpha = 0 (no jumps)
    c0 = cond(fl)
    lo = np.zeros(n, dtype=np.int64); hi = np.full(n, M, dtype=np.int64)  # smallest m with cond at srt[m] true; M = never
    # condition at the largest threshold < 1
    rows = np.arange(n)
    for _ in range(int(np.ceil(np.log2(M + 1))) + 1):
        mid = (lo + hi) // 2
        midc = np.minimum(mid, M - 1)
        thr = srt[rows, midc]
        y = fl + (ak <= thr[:, None])
        ok = cond(y) & (mid < M)
        hi = np.where(ok, mid, hi); lo = np.where(ok, lo, mid + 1)
        if np.all(lo >= hi): break
    m = hi
    a = np.where(m >= M, 1.0, srt[rows, np.minimum(m, M - 1)])
    kb = np.where(m >= M, 10**9, ks[np.take_along_axis(order, np.minimum(m, M - 1)[:, None], axis=1)[:, 0]].astype(np.int64))
    a = np.where(c0, 0.0, a); kb = np.where(c0, 0, kb)
    # a at alpha=1 threshold with ak==1 entries: srt value 1.0 -> treat as never
    kb = np.where(a >= 1.0, 10**9, kb); a = np.where(a >= 1.0, 1.0, a)
    a_all[s:s+n] = a; k_all[s:s+n] = kb
h = 1.0 / G
# pieces: boundary where binding k changes or a wraps (jump inconsistent with slope k)
dk = k_all[1:] != k_all[:-1]
slope = np.where(np.abs(k_all[:-1]) < 10**8, k_all[:-1], 0).astype(np.float64)
da = a_all[1:] - a_all[:-1]
wrap = np.abs(da - slope * h) > 0.5
P = 1 + int(np.sum(dk | wrap))
jumps = int(np.sum(wrap & ~dk)); switches = int(np.sum(dk))
sel = (k_all != 0) & (k_all < 10**8)
kabs = np.abs(k_all[sel]).astype(np.float64)
res = dict(R=R, W=W, gamma=gamma, G=G, pieces=P, switches=switches, wraps_without_switch=jumps,
           frac_always=float(np.mean(k_all == 0)), frac_never=float(np.mean(k_all >= 10**8)),
           kabs_mean=float(kabs.mean()), kabs_median=float(np.median(kabs)), kabs_max=float(kabs.max()),
           frac_gt_R23=float(np.mean(kabs > R**(2/3))), frac_gt_2R23=float(np.mean(kabs > 2*R**(2/3))),
           R23=R**(2/3), var_a=float(np.sum(np.abs(np.where(wrap, 0.0, da)))),
           kabs_hist=np.histogram(kabs, bins=np.unique(np.concatenate([[0.5], np.geomspace(1, W + 1, 25)])))[0].tolist(),
           time=time.time() - t0)
print(json.dumps(res))
json.dump(dict(res, a=a_all.tolist() if G <= 20000 else None, k=k_all.tolist() if G <= 20000 else None), open(f"pieces_R{int(R)}_G{G}.json", "w"))
