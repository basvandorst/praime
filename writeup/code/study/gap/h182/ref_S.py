#!/usr/bin/env python3
"""Referee of Theorem S (h181): own code from the definitions.
h_gamma(beta) = min_k (k^2 gamma + ||k beta||), rho = int h, S = sum_x (h_{gamma_x}(beta'_x) - rho(gamma_x)).
Part A: envelope constants (Lemma E, Lemma J) at gamma = 1e-3..1e-6, with the position of the sup.
Part B: S at Y = 1e9, X = Y^0.45 (whole block) and X = Y^0.5 (first 20000 points), exact h per x,
        rho by exact envelope integrals at spline nodes (held-out check), and the bound terms.
"""
import numpy as np, json, time, math, sys
from scipy.interpolate import CubicSpline

t0 = time.time()
OUT = {}

def envelope(gamma, M=1 << 21, want_k=False):
    """h_gamma on the grid beta_i = i/M, i = 0..M (inclusive), and the minimiser k."""
    W = int(1.145 * gamma ** (-1 / 3)) + 3
    beta = np.arange(M + 1, dtype=np.float64) / M
    h = np.full(M + 1, np.inf)
    kstar = np.zeros(M + 1, dtype=np.int32) if want_k else None
    for k in range(1, W + 1):
        kb = k * beta
        v = k * k * gamma + np.abs(kb - np.rint(kb))
        if want_k:
            m = v < h
            kstar[m] = k
            h = np.where(m, v, h)
        else:
            np.minimum(h, v, out=h)
    return beta, h, kstar

def rho_exact(gamma, M=1 << 21):
    beta, h, _ = envelope(gamma, M)
    return float(np.trapezoid(h, dx=1.0 / M))

# ---------------- Part A: Lemma E / Lemma J ----------------
A_res = {}
for g in (1e-3, 1e-4, 1e-5, 1e-6):
    M = 1 << 22
    beta, h, kstar = envelope(g, M, want_k=True)
    d = 1.0 / M
    rho = float(np.trapezoid(h, dx=d))
    # A(beta) = int_0^beta (h - rho): cumulative trapezoid
    f = h - rho
    A = np.concatenate(([0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * d)))
    i = int(np.argmax(np.abs(A)))
    supA = float(np.abs(A[i])); bA = float(beta[i])
    # value at beta = rho - gamma against -(rho-gamma)^2/2
    j = int(round((rho - g) * M)); A_at_rho = float(A[j]); pred = -(rho - g) ** 2 / 2
    # k* cell of k = 1 around 0: half-width
    w1 = float(np.argmax(kstar != 1) * d)
    # A'(beta) = int_0^beta (k*^2 - rho'), rho' = int k*^2
    k2 = kstar.astype(np.float64) ** 2
    rhop = float(np.trapezoid(k2, dx=d))
    f2 = k2 - rhop
    Ap = np.concatenate(([0.0], np.cumsum(0.5 * (f2[1:] + f2[:-1]) * d)))
    i2 = int(np.argmax(np.abs(Ap))); supAp = float(np.abs(Ap[i2])); bAp = float(beta[i2])
    # slopes and total slope jump J, total variation TV
    s = np.diff(h) / d
    J = float(np.sum(np.abs(np.diff(s))))
    TV = float(np.sum(np.abs(np.diff(h))))
    # number of linear pieces (distinct rounded slopes runs) and kink count
    sr = np.rint(s).astype(np.int64)
    kinks = int(np.sum(sr[1:] != sr[:-1]))
    # mean absolute deviation and sup of |h - rho| (trivial bounds)
    MAD = float(np.trapezoid(np.abs(f), dx=d)); supf = float(np.max(np.abs(f)))
    K0 = 1.1447 * g ** (-1 / 3); T0 = (1.5) ** (2 / 3) * g ** (1 / 3)
    A_res[str(g)] = dict(rho=rho, rho_g13=rho * g ** (-1 / 3), supA_g23=supA * g ** (-2 / 3), argmax_beta_over_g13=bA * g ** (-1 / 3),
                         A_at_rho_minus_g_g23=A_at_rho * g ** (-2 / 3), pred_minus_half_rho2_g23=pred * g ** (-2 / 3),
                         k1_cell_halfwidth_over_g13=w1 * g ** (-1 / 3),
                         rhop_g23=rhop * g ** (2 / 3), supAp_g13=supAp * g ** (1 / 3), argmax_Ap_over_g13=bAp * g ** (-1 / 3),
                         J_gamma=J * g, J_over_K0cubed=J / K0 ** 3, kinks=kinks, kinks_over_K0sq=kinks / K0 ** 2,
                         TV_g13=TV * g ** (1 / 3), MAD_g13=MAD * g ** (-1 / 3), sup_absf_g13=supf * g ** (-1 / 3),
                         trivial_supA_bound_g13=0.5 * MAD * g ** (-1 / 3), K0=K0, T0=T0)
    print(g, json.dumps(A_res[str(g)]), flush=True)
OUT['partA'] = A_res
print('partA done', time.time() - t0, flush=True)

# ---------------- Part B: S on two blocks at Y = 1e9 ----------------
def block_S(Y, X, npts=None, nodes=70, M=1 << 21):
    xs = np.arange(X + 1, 2 * X + 1, dtype=np.int64)
    if npts is not None and len(xs) > npts:
        xs = xs[:npts]
    gam = Y / xs.astype(np.float64) ** 3
    # beta' = {Y/x^2} exactly with integers
    x2 = xs * xs
    bp = (Y % x2) / x2.astype(np.float64)
    gmin, gmax = gam.min(), gam.max()
    lg = np.linspace(math.log(gmin) - 1e-9, math.log(gmax) + 1e-9, nodes)
    vals = np.array([rho_exact(math.exp(l), M) * math.exp(-l / 3) for l in lg])
    cs = CubicSpline(lg, vals)
    # held-out check at 9 midpoints
    held = []
    for l in (lg[:-1] + lg[1:])[::max(1, (nodes - 1) // 9)] / 2:
        ex = rho_exact(math.exp(l), M) * math.exp(-l / 3)
        held.append(abs(float(cs(l)) - ex))
    rho_x = cs(np.log(gam)) * gam ** (1 / 3)
    # exact h per x
    W = int(1.145 * gmin ** (-1 / 3)) + 3
    h = np.full(len(xs), np.inf)
    for k in range(1, W + 1):
        kb = k * bp
        v = k * k * gam + np.abs(kb - np.rint(kb))
        np.minimum(h, v, out=h)
    S = float(np.sum(h - rho_x))
    # also the split by sweeps count and K0 etc
    u1 = Y / float(xs[0]) ** 2; u2 = Y / float(xs[-1]) ** 2
    sweeps = u1 - u2
    K0 = 1.1447 * X * Y ** (-1 / 3); T0 = 1.5 ** (2 / 3) * gmax ** (1 / 3)
    b_h181 = 1.0 * (0.75 * Y / X ** 2 + 6) + 1.6 * K0 + 3 * T0
    b_ref_E = 1.46 * (0.75 * Y / X ** 2 + 4) + 0.98 * K0 + 3 * T0           # corrected constants, Lemma E (c = 0.25)
    b_trivial = 1.46 * (0.75 * Y / X ** 2 + 4) + 4.4 * X ** 2 * Y ** (-2 / 3) + 3 * T0  # no Lemma E
    mu_block = 0.6925 * Y ** (1 / 3) * math.log(float(xs[-1]) / float(xs[0]))
    return dict(Y=Y, X=X, points=len(xs), sweeps=sweeps, K0=K0, T0=T0, S=S, held_out_max_err_rho_g13=max(held),
                held_out_total_err_in_S=max(held) * np.sum(gam ** (1 / 3)),
                bound_h181=b_h181, bound_ref_lemmaE=b_ref_E, bound_trivial=b_trivial, mu_block=mu_block,
                S_over_mu=S / mu_block)

B = {}
for X, npts in ((11220, None), (31623, 20000)):
    r = block_S(10 ** 9, X, npts)
    B[str(X)] = r
    print(json.dumps(r), flush=True)
OUT['partB'] = B
OUT['secs'] = time.time() - t0
json.dump(OUT, open('/tmp/claude-1000/s/369893850648/scratchpad/gapH182/ref_S.json', 'w'), indent=1)
print('done', OUT['secs'])
