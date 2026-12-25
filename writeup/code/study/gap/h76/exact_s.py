"""Exact-in-s evaluation of P_edge(lambda, phi) = int_0^1 ds |B_{m1} \\ union_{m<m1} A_m|.

Convention as in h42/pedge_exact.py. For fixed (lambda, phi) the theta_0-measure P(s) is piecewise linear in s with
kinks only where two arc endpoints coincide (mod 1). Support: P(s) > 0 needs B to meet the gap of A_{m1-1}, i.e.
||s|| < r = (LB + 1 - W_{m1-1})/2 (B and that gap have centres s apart). P(s) = P(-s). So
   int_0^1 P ds = 2 * sum over consecutive candidate kinks in [0, min(r, 1/2)] of P(midpoint) * width   (exact).
"""
import numpy as np
import sys

def arcs(lam, phi):
    """returns m1, LB, list of (centre_coeff m, half-length) for A_m (m<m1); B centre = 1/2 - m1 s."""
    m1 = int(max(0, np.ceil(lam / 8 - phi - 1e-15)))
    W = 2 * np.sqrt(2 * (np.arange(m1 + 1) + phi) / lam)
    LB = min(W[m1] - 1, 1.0)
    return m1, LB, W[:m1]

def P_at(s, m1, LB, W, rel):
    """P(s) for array s; rel = indices of relevant arcs. Exact union-of-arcs measure on the circle."""
    s = np.asarray(s, float)
    K = len(s)
    if LB >= 1.0:
        Bc = np.zeros(K); Bh = 0.5
    else:
        Bc = np.mod(0.5 - m1 * s, 1.0); Bh = LB / 2
    # shift coordinates so that B is centred at 1/2: theta -> theta - Bc + 1/2; then B = [1/2 - Bh, 1/2 + Bh], no wrap
    if len(rel) == 0:
        return np.full(K, 2 * Bh)
    c = np.mod(-np.outer(s, rel) - Bc[:, None] + 0.5, 1.0)        # (K, R) centres of A in shifted coords
    h = (W[rel] / 2)[None, :]
    a = c - h; b = c + h                                           # may spill out of [0,1)
    # intervals on the line: [a,b], [a+1,b+1], [a-1,b-1] all clipped to B = [L, U]
    L = 0.5 - Bh; U = 0.5 + Bh
    st = np.concatenate([a, a + 1, a - 1], 1); en = np.concatenate([b, b + 1, b - 1], 1)
    st = np.maximum(st, L); en = np.minimum(en, U); en = np.maximum(en, st)
    order = np.argsort(st, axis=1)
    st = np.take_along_axis(st, order, 1); en = np.take_along_axis(en, order, 1)
    cur = np.full(K, -1.0); tot = np.zeros(K)
    for j in range(st.shape[1]):
        ss = np.maximum(st[:, j], cur); tot += np.maximum(0.0, en[:, j] - ss); cur = np.maximum(cur, en[:, j])
    return 2 * Bh - tot

def pedge_phi(lam, phi, return_K=False):
    """int_0^1 ds P(edge | lam, phi, s), exact (piecewise-linear integration)."""
    m1, LB, W = arcs(lam, phi)
    if m1 == 0:
        return (LB, 0) if return_K else LB
    if LB >= 1.0:
        # B is the full circle: P(s) = 1 - |union A_m|; support is everything
        r = 0.5
    else:
        g1 = 1 - W[m1 - 1]
        r = min(0.5, (LB + g1) / 2)
    # relevant arcs: A_m can meet B for some s in [0, r]: centre distance >= 1/2 - (m1-m) r  must be < (W_m + LB)/2
    ms = np.arange(m1)
    dmin = np.maximum(0.0, 0.5 - (m1 - ms) * r)
    rel = ms[dmin < (W + LB) / 2 + 1e-12]
    # endpoints: for A_m: c = -m s +- W_m/2 ; for B: c = 1/2 - m1 s +- LB/2 ; (coefficient alpha = -m, const)
    alpha = np.concatenate([-rel, -rel, [-m1, -m1]]).astype(float)
    const = np.concatenate([-W[rel] / 2, W[rel] / 2, [0.5 - LB / 2, 0.5 + LB / 2]])
    # coincidence: const_i - const_j + (alpha_i - alpha_j) s = k
    da = alpha[:, None] - alpha[None, :]; dc = const[:, None] - const[None, :]
    iu = np.triu_indices(len(alpha), 1)
    da = da[iu]; dc = dc[iu]
    keep = da != 0
    da = da[keep]; dc = dc[keep]
    # s = (k - dc)/da in [0, r]: k between dc and dc + da r (either order)
    lo = np.minimum(dc, dc + da * r); hi = np.maximum(dc, dc + da * r)
    kmin = np.ceil(lo - 1e-12).astype(int); kmax = np.floor(hi + 1e-12).astype(int)
    pts = [np.array([0.0, r])]
    maxoff = int((kmax - kmin).max()) if len(kmin) else -1
    for off in range(maxoff + 1):
        k = kmin + off
        ok = k <= kmax
        sv = (k[ok] - dc[ok]) / da[ok]
        pts.append(sv)
    bp = np.unique(np.clip(np.concatenate(pts), 0.0, r))
    mids = (bp[:-1] + bp[1:]) / 2; wid = np.diff(bp)
    tot = 0.0
    CH = 4096
    for i in range(0, len(mids), CH):
        tot += np.dot(P_at(mids[i:i + CH], m1, LB, W, rel), wid[i:i + CH])
    val = 2 * tot
    return (val, len(mids)) if return_K else val

if __name__ == "__main__":
    import time
    sys.path.insert(0, '/home/bas/praime/writeup/code/study/gap/h42')
    from pedge_exact import pedge_given
    rng = np.random.default_rng(1)
    for lam, phi in [(3.0, 0.3), (5.0, 0.7), (10.0, 0.2), (30.0, 0.55), (100.0, 0.1), (300.0, 0.9), (1000.0, 0.4)]:
        t = time.time(); v, K = pedge_phi(lam, phi, True); dt = time.time() - t
        Ns = 400000
        sg = (np.arange(Ns) + 0.5) / Ns
        ref = pedge_given(lam, phi, sg).mean()
        print(f"lam={lam} phi={phi} exact={v:.12f} grid4e5={ref:.12f} diff={v-ref:.2e} K={K} t={dt:.2f}s")
