# gapH62: mixed cells (k2 != 0) of the cluster large sieve for the hyperbola arc.
# Directions v = (q, p') primitive, slope p'/q in [1, Y^0.18), n = q p', lambda = 2 n^{3/2}/sqrt(Y),
# s_v = (p'^{-1} mod q)/q, h_v = 2 sqrt(n), G = r h_v with r = sqrt(Y).
# Fourier coefficient c_hat_v(k) = int int F_v(phi, theta) e(-k1 phi - k2 theta) dphi dtheta with
# F_v the h42 edge indicator (first non-empty line m has two points): W_m = 2 sqrt(2(m+phi)/lambda),
# d_m = ||theta + m s||, non-empty iff d_m < W_m/2, two points iff 1 - d_m < W_m/2.
# Computed: (a) near-resonant pair count at scale 1/H for xi = h_v (k1 + k2 s_v) vs Poisson,
# (b) the bilinear form B = sum_{pairs} c_v conj(c_w) phi_hat(H (xi_v - xi_w)) e(R (xi_v - xi_w)),
# (c) single-r mixed Weyl sums W(r) (smooth form and floor form) for random r.
import sys, json, math, numpy as np
from math import gcd

Y0 = float(sys.argv[1]) if len(sys.argv) > 1 else 1e9
H = float(sys.argv[2]) if len(sys.argv) > 2 else 20.0
LAM_LO, LAM_HI = 0.3, 6.0
R = math.sqrt(Y0)
slope_max = Y0 ** 0.18
n_lo = (LAM_LO * R / 2) ** (2 / 3)
n_hi = (LAM_HI * R / 2) ** (2 / 3)

# directions
dirs = []
for q in range(1, int(math.sqrt(n_hi)) + 2):
    pmin = max(q, int(n_lo // q))
    pmax = min(int(q * slope_max), int(n_hi // q) + 1)
    for p in range(pmin, pmax + 1):
        if p < q or p >= q * slope_max:
            continue
        n = q * p
        if n < n_lo or n > n_hi or gcd(q, p) != 1:
            continue
        e = pow(p, -1, q) if q > 1 else 0
        dirs.append((q, p, n, e))
D = len(dirs)
q_arr = np.array([d[0] for d in dirs], float)
p_arr = np.array([d[1] for d in dirs], float)
n_arr = np.array([d[2] for d in dirs], float)
e_arr = np.array([d[3] for d in dirs], float)
s_arr = e_arr / q_arr
lam = 2 * n_arr ** 1.5 / R
h_arr = 2 * np.sqrt(n_arr)
T = Y0 ** (1 / 6)

# indicator on a grid in (phi, theta) for each direction
NG = 48
phi = (np.arange(NG) + 0.5) / NG
tht = (np.arange(NG) + 0.5) / NG
PHI, THT = np.meshgrid(phi, tht, indexing="ij")  # NG x NG


def indicator(l, s):
    # returns NG x NG array of 0/1
    first_found = np.zeros_like(PHI, bool)
    edge = np.zeros_like(PHI, bool)
    mmax = int(l / 8 * 2 + 6)
    for m in range(mmax + 1):
        W = 2 * np.sqrt(2 * (m + PHI) / l)
        d = np.abs(((THT + m * s) + 0.5) % 1.0 - 0.5)
        nonempty = d < W / 2
        two = (1 - d) < W / 2
        new = nonempty & ~first_found
        edge |= new & two
        first_found |= nonempty
        if first_found.all():
            break
    return edge.astype(float)


def chat(l, s, ks):
    F = indicator(l, s)
    out = []
    for (k1, k2) in ks:
        ph = np.exp(-2j * np.pi * (k1 * PHI + k2 * THT))
        out.append((F * ph).mean())
    return out


KS = [(0, 1), (1, 1), (1, 0)]
C = np.zeros((D, len(KS)), complex)
for i in range(D):
    C[i] = chat(lam[i], s_arr[i], KS)

res = {"Y0": Y0, "H": H, "D": D, "T": T, "n_range": [n_lo, n_hi], "mean_abs_c": {}}
rng = np.random.default_rng(1)
out_lines = []
for ki, (k1, k2) in enumerate(KS):
    c = C[:, ki]
    xi = h_arr * (k1 + k2 * s_arr)
    # near-resonant pairs
    order = np.argsort(xi)
    xs = xi[order]
    cs = c[order]
    # kernel: phi_hat(x) = max(0, 1 - |x|) (Fejer-type), support |xi - xi'| < 1/H
    pairs = 0
    B = 0.0 + 0j
    Babs = 0.0
    j0 = 0
    for i in range(D):
        while xs[i] - xs[j0] > 1 / H:
            j0 += 1
        for j in range(j0, i):
            eta = xs[i] - xs[j]
            w = max(0.0, 1 - H * eta)
            pairs += 1
            term = cs[i] * np.conj(cs[j]) * w * np.exp(2j * np.pi * R * eta)
            B += 2 * term.real  # both orderings
            Babs += 2 * abs(cs[i] * cs[j]) * w
    span = xs[-1] - xs[0]
    poisson_pairs = D * (D - 1) / span / H  # expected count of ordered-unordered pairs within 1/H
    diag = float(np.sum(np.abs(c) ** 2))
    # single-r Weyl sums: smooth form and floor form
    Ws, Wf = [], []
    for _ in range(50):
        r = R + rng.uniform(0, H)
        G = r * h_arr
        Ws.append(abs(np.sum(c * np.exp(2j * np.pi * (k1 * G + k2 * s_arr * G)))))
        Wf.append(abs(np.sum(c * np.exp(2j * np.pi * (k1 * G + k2 * np.floor(G) * e_arr / q_arr)))))
    Ws, Wf = np.array(Ws), np.array(Wf)
    res["mean_abs_c"][f"{k1},{k2}"] = float(np.mean(np.abs(c)))
    res[f"k={k1},{k2}"] = {
        "pairs": pairs, "poisson_pairs": poisson_pairs, "span": float(span),
        "diag": diag, "B": float(B.real), "Babs": Babs,
        "sqrt_pairs_scale": float(math.sqrt(pairs) * np.mean(np.abs(c)) ** 2) if pairs else 0.0,
        "W_smooth_rms": float(np.sqrt(np.mean(Ws ** 2))), "W_smooth_max": float(Ws.max()),
        "W_floor_rms": float(np.sqrt(np.mean(Wf ** 2))), "W_floor_max": float(Wf.max()),
        "sqrt_diag": float(math.sqrt(diag)),
    }
    out_lines.append(f"k=({k1},{k2}): D={D} pairs={pairs} poisson={poisson_pairs:.0f} diag={diag:.3f} "
                     f"B={B.real:+.3f} Babs={Babs:.3f} sqrt-scale={res[f'k={k1},{k2}']['sqrt_pairs_scale']:.3f} "
                     f"|W|rms smooth={res[f'k={k1},{k2}']['W_smooth_rms']:.3f} floor={res[f'k={k1},{k2}']['W_floor_rms']:.3f} "
                     f"sqrt(diag)={math.sqrt(diag):.3f} max smooth={Ws.max():.3f} floor={Wf.max():.3f}")
print(f"Y0={Y0:g} H={H:g} T={T:.2f} D={D} n in [{n_lo:.0f},{n_hi:.0f}] mean|c|: " +
      ", ".join(f"{k}:{v:.4f}" for k, v in res["mean_abs_c"].items()))
print("\n".join(out_lines))
json.dump(res, open(f"/tmp/claude-1000/s/369893850648/scratchpad/gapH62/mixed_{int(Y0)}_{int(H)}.json", "w"), indent=1)
