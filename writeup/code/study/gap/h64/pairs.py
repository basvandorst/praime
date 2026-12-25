# gapH64: decompose the pure-norm k=(1,0) near-resonant bilinear form on h62's data (exact c_hat, NG=48 grid),
# and compute the window variance of the pure Fourier component directly.
import sys, json, math, numpy as np
from math import gcd
Y0 = float(sys.argv[1]); H = float(sys.argv[2])
LAM_LO, LAM_HI = 0.3, 6.0
R = math.sqrt(Y0); slope_max = Y0 ** 0.18
n_lo = (LAM_LO * R / 2) ** (2 / 3); n_hi = (LAM_HI * R / 2) ** (2 / 3)
dirs = []
for q in range(1, int(math.sqrt(n_hi)) + 2):
    for p in range(max(q, int(n_lo // q)), min(int(q * slope_max), int(n_hi // q) + 1) + 1):
        if p < q or p >= q * slope_max: continue
        n = q * p
        if n < n_lo or n > n_hi or gcd(q, p) != 1: continue
        dirs.append((q, p, n, pow(p, -1, q) if q > 1 else 0))
D = len(dirs)
q_arr = np.array([d[0] for d in dirs], float); n_arr = np.array([d[2] for d in dirs], float)
s_arr = np.array([d[3] for d in dirs], float) / q_arr
lam = 2 * n_arr ** 1.5 / R; h_arr = 2 * np.sqrt(n_arr); T = Y0 ** (1 / 6)
NG = 48
phi = (np.arange(NG) + 0.5) / NG; PHI, THT = np.meshgrid(phi, phi, indexing="ij")
def indicator(l, s):
    first = np.zeros_like(PHI, bool); edge = np.zeros_like(PHI, bool)
    for m in range(int(l / 4 + 6) + 1):
        W = 2 * np.sqrt(2 * (m + PHI) / l); d = np.abs(((THT + m * s) + 0.5) % 1.0 - 0.5)
        ne = d < W / 2; two = (1 - d) < W / 2
        edge |= ne & ~first & two; first |= ne
        if first.all(): break
    return edge.astype(float)
ph10 = np.exp(-2j * np.pi * PHI)
c = np.array([(indicator(lam[i], s_arr[i]) * ph10).mean() for i in range(D)])
diag = float(np.sum(np.abs(c) ** 2))
# same-n pairs (exact resonance, phase 1, weight 1)
same = 0.0; same_pairs = 0
order = np.argsort(n_arr); ns = n_arr[order]; cs = c[order]
i = 0
while i < D:
    j = i
    while j < D and ns[j] == ns[i]: j += 1
    if j - i > 1:
        blk = cs[i:j]; same += abs(blk.sum()) ** 2 - np.sum(np.abs(blk) ** 2); same_pairs += (j - i) * (j - i - 1)
    i = j
# near-resonant n != n' pairs with Fejer weight, phases at 20 values of R' in [R, R+H]
xi = h_arr; o = np.argsort(xi); xs = xi[o]; cx = c[o]; nx = n_arr[o]
Rs = R + np.linspace(0, H, 20, endpoint=False)
B = np.zeros(20); Babs = 0.0; npairs = 0; j0 = 0
for i in range(D):
    while xs[i] - xs[j0] > 1 / H: j0 += 1
    for j in range(j0, i):
        if nx[i] == nx[j]: continue
        eta = xs[i] - xs[j]; w = max(0.0, 1 - H * eta)
        if w == 0: continue
        t = cx[i] * np.conj(cx[j]) * w
        B += 2 * (t * np.exp(2j * np.pi * Rs * eta)).real; Babs += 2 * abs(t); npairs += 1
# direct window variance of the pure component: (1/H) int |sum c e(2 pi r h_v)|^2 dr, r in [R, R+H]
rr = R + np.linspace(0, H, 4000, endpoint=False)
W = np.exp(2j * np.pi * np.outer(rr, h_arr)) @ c
var_w = float(np.mean(np.abs(W) ** 2))
# Fejer-weighted total (what B+diag+same approximates with the triangle window)
res = dict(Y0=Y0, H=H, D=D, T=T, diag=diag, same_n=float(same), same_pairs=same_pairs, same_frac=float(same / diag),
           near_pairs=npairs, Babs=Babs, B_mean_over_R=float(B.mean()), B_min=float(B.min()), B_max=float(B.max()),
           B_at_R=float(B[0]), B_frac_mean=float(B.mean() / diag), trivial=diag + float(same_pairs and Babs) + Babs,
           var_w_flat=var_w, var_w_over_diag=var_w / diag, var_w_over_diag_plus_same=var_w / (diag + same))
print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in res.items()}))
json.dump(res, open(f"pairs_{int(Y0)}_{int(H)}.json", "w"), indent=1)
