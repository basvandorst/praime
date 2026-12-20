import time
import mpmath as mp

# ==============================================================================
# 1. FAST 70-DIGIT GAUSS-LEGENDRE QUADRATURE (500x FASTER THAN N^2 mp.quad!)
# ==============================================================================
def gauss_legendre_nodes(n):
    """Computes n Gauss-Legendre nodes & weights on [-1, 1] at current mp.dps."""
    half = (n + 1) // 2
    nodes = [mp.mpf(0)] * n
    weights = [mp.mpf(0)] * n
    pi = mp.pi
    for i in range(half):
        x = mp.cos(pi * (mp.mpf(i) + mp.mpf('0.75')) / (mp.mpf(n) + mp.mpf('0.5')))
        for _ in range(7):
            p0, p1 = mp.mpf(1), x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2*k - 1)*x*p1 - (k - 1)*p0) / k
            dp = n * (x*p1 - p0) / (x*x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mp.eps * 4:
                break
        w = 2 / ((1 - x*x) * dp * dp)
        nodes[i] = -x
        nodes[n - 1 - i] = x
        weights[i] = weights[n - 1 - i] = w
    return nodes, weights

def build_operators_fast(c, N=38, dps=65, n_gl=56, n_panels=4, verify_quad=False):
    mp.mp.dps = dps + 12  # extra guard digits
    a = mp.log(mp.mpf(c)) / 2
    two_a = 2 * a
    omegas = [(2*j + 1) * mp.pi / two_a for j in range(N)]

    # 4-panel Gauss-Legendre on [0, 2a] (total n_gl * n_panels = 224 nodes -> >65 digits!)
    gl_x, gl_w = gauss_legendre_nodes(n_gl)
    xs, ws = [], []
    h_pan = two_a / n_panels
    for p_idx in range(n_panels):
        lo = p_idx * h_pan
        mid = lo + h_pan / 2
        half = h_pan / 2
        for gx, gw in zip(gl_x, gl_w):
            xs.append(mid + half * gx)
            ws.append(half * gw)

    # Precompute smooth Archimedean kernel factors ONCE across all 224 nodes
    K_vals = [2 * mp.exp(-x/2) / (1 - mp.exp(-2*x)) for x in xs]
    E_vals = [mp.exp(-2*x) / x for x in xs]
    x_over_2a = [x / two_a for x in xs]

    # Only 3*N 1D integrals S_k, C_k, X_k (instead of N*(N+1)/2 2D calls!)
    S = [mp.mpf(0)] * N
    C = [mp.mpf(0)] * N
    X = [mp.mpf(0)] * N
    for k in range(N):
        wk = omegas[k]
        sk = ck = xk = mp.mpf(0)
        for m in range(len(xs)):
            ang = wk * xs[m]
            sv = mp.sin(ang)
            cv = mp.cos(ang)
            wm = ws[m]
            km = K_vals[m]
            sk += wm * km * sv
            ck += wm * (E_vals[m] - km * cv)
            xk += wm * km * x_over_2a[m] * cv
        S[k], C[k], X[k] = sk, ck, xk

    # Prime powers p^m <= c
    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    ppows = []
    for p in primes:
        m = 1
        while p**m <= c:
            ppows.append((m * mp.log(p), 2 * mp.log(p) / mp.power(p, mp.mpf(m)/2)))
            m += 1

    # Precompute sin/cos at prime-power points u = m ln p
    sin_u = [[mp.sin(omegas[k] * u) for k in range(N)] for u, _ in ppows]
    cos_u = [[mp.cos(omegas[k] * u) for k in range(N)] for u, _ in ppows]

    # Assemble A_c in O(N^2) pure arithmetic (ZERO quadrature calls!)
    Ac = mp.matrix(N, N)
    diag_const = mp.e1(4*a) - mp.log(mp.pi)
    for j in range(N):
        wj = omegas[j]
        # Diagonal j == j
        val = diag_const + C[j] + X[j] - S[j] / (two_a * wj)
        for pi_idx, (u, weight) in enumerate(ppows):
            hjj = (1 - u/two_a) * cos_u[pi_idx][j] + sin_u[pi_idx][j] / (two_a * wj)
            val -= weight * hjj
        Ac[j, j] = val

        # Off-diagonal k > j
        for k in range(j + 1, N):
            wk = omegas[k]
            sgn = 1 if ((j + k) & 1) == 0 else -1
            denom = a * (wj*wj - wk*wk)
            val = -sgn * (wj * S[k] - wk * S[j]) / denom
            for pi_idx, (u, weight) in enumerate(ppows):
                hjk = sgn * (wj * sin_u[pi_idx][k] - wk * sin_u[pi_idx][j]) / denom
                val -= weight * hjk
            Ac[j, k] = Ac[k, j] = val

    if verify_quad:
        # Self-verify Archimedean (0,0) entry against mp.quad!
        w0 = omegas[0]
        h00 = lambda x: (1 - x/two_a)*mp.cos(w0*x) + mp.sin(w0*x)/(two_a*w0)
        ref = diag_const + mp.quad(lambda x: mp.exp(-2*x)/x - 2*mp.exp(-x/2)*h00(x)/(1-mp.exp(-2*x)), [0, two_a])
        fast_arch00 = diag_const + C[0] + X[0] - S[0]/(two_a*w0)
        print(f"  [Quadrature self-check vs mp.quad: err = {mp.nstr(abs(ref - fast_arch00), 4)}]")

    # psi_pole(x) = cosh(x/2) in orthonormal cosine basis
    psi = mp.matrix(N, 1)
    ch_a2 = mp.cosh(a / 2)
    inv_sqa = 2 / mp.sqrt(a)
    for j in range(N):
        wj = omegas[j]
        sgn = 1 if (j & 1) == 0 else -1
        psi[j] = inv_sqa * sgn * wj * ch_a2 / (mp.mpf('0.25') + wj*wj)

    QWc = Ac + 2 * (psi * psi.T)
    mp.mp.dps = dps
    return a, omegas, psi, Ac, QWc

# ==============================================================================
# 2. FULL 4-WAY HYPOTHESIS H3 DIAGNOSTIC SUITE
# ==============================================================================
def probe_H3(c, N=38, dps=65, verify_quad=False):
    t0 = time.time()
    a, omegas, psi, Ac, QWc = build_operators_fast(c, N=N, dps=dps, verify_quad=verify_quad)
    t_asm = time.time() - t0

    mu, U = mp.eigh(Ac)
    lam, V = mp.eigh(QWc)
    t_eig = time.time() - t0 - t_asm

    # Basis matrix Phi on fine 200-point grid in (0, a)
    M_grid = 200
    xs = [a * mp.mpf(i) / (M_grid + 1) for i in range(1, M_grid + 1)]
    inv_sqa = 1 / mp.sqrt(a)

    def eval_vec(vec):
        out = []
        for x in xs:
            s = mp.mpf(0)
            for j in range(N):
                s += vec[j] * mp.cos(omegas[j] * x)
            out.append(s * inv_sqa)
        return out

    u1_vec = [U[j, 0] for j in range(N)]
    u2_vec = [U[j, 1] for j in range(N)]
    eta_vec = [V[j, 0] for j in range(N)]

    u1_x = eval_vec(u1_vec)
    if u1_x[0] < 0: u1_x = [-v for v in u1_x]; u1_vec = [-v for v in u1_vec]
    u2_x = eval_vec(u2_vec)
    if u2_x[0] < 0: u2_x = [-v for v in u2_x]; u2_vec = [-v for v in u2_vec]
    eta_x = eval_vec(eta_vec)
    if eta_x[0] < 0: eta_x = [-v for v in eta_x]; eta_vec = [-v for v in eta_vec]

    # 1) Nodal count of u2 on (0, a)
    nodes_idx = [i for i in range(M_grid - 1) if u2_x[i] * u2_x[i + 1] <= 0]
    n_nodes = len(nodes_idx)
    x0_frac = float(xs[nodes_idx[0]] / a) if n_nodes >= 1 else -1.0

    # 2) Riesz-Monotonicity & Single-Crossing of g(x) = cosh(x/2) / u1(x)
    g_vals = [mp.cosh(xs[i] / 2) / u1_x[i] for i in range(M_grid)]
    diffs = [g_vals[i + 1] - g_vals[i] for i in range(M_grid - 1)]
    strictly_inc = all(d > 0 for d in diffs)
    min_dg = min(diffs)
    u1_dec = all(u1_x[i + 1] < u1_x[i] for i in range(M_grid - 1))

    if n_nodes == 1:
        k0 = nodes_idx[0]
        left_max = max(g_vals[:k0 + 1])
        right_min = min(g_vals[k0 + 1:])
        single_cross_margin = right_min - left_max
        single_cross_ok = (single_cross_margin > 0)
    else:
        single_cross_margin = mp.mpf(0)
        single_cross_ok = False

    # 3) Overlaps & Secular Dominance W_c(mu_2^-)
    psi_norm2 = sum(psi[j]**2 for j in range(N))
    ov = [sum(psi[j] * U[j, k] for j in range(N))**2 for k in range(N)]
    R_sec = 2 * ov[0] / (mu[1] - mu[0])
    S_tail = mp.mpf(1) + sum(2 * ov[k] / (mu[k] - mu[1]) for k in range(2, N))
    secular_dom = (S_tail > R_sec)

    # 4) SMW Resolvent kernel sign on coarse 12-point grid (small mu vs large mu)
    xs_c = [a * mp.mpf(i) / 13 for i in range(1, 13)]
    Phi_c = mp.matrix([[mp.cos(omegas[j] * x) * inv_sqa for j in range(N)] for x in xs_c])
    # Spectral reconstruction of (QWc + shift)^{-1} (no matrix inversion needed!)
    def min_resolvent(shift):
        inv_l = [1 / (lam[k] + shift) for k in range(N)]
        PV = Phi_c * V
        m_val = mp.mpf('1e99')
        for r1 in range(12):
            for r2 in range(r1, 12):
                val = sum(PV[r1, k] * PV[r2, k] * inv_l[k] for k in range(N))
                if val < m_val: m_val = val
        return m_val

    minK_small = min_resolvent(mp.mpf('1e-10'))
    minK_large = min_resolvent(mp.mpf('50'))

    print(f"\n==================== c = {c} (N={N}, asm={t_asm:.2f}s, eig={t_eig:.2f}s) ====================")
    print(f"  Interlacing:  mu1  = {mp.nstr(mu[0], 7)}  <  lam1 = {mp.nstr(lam[0], 7)}")
    print(f"                mu2  = {mp.nstr(mu[1], 7)}  <  lam2 = {mp.nstr(lam[1], 7)}")
    print(f"  Gaps:         lam2/lam1 = {mp.nstr(lam[1]/lam[0], 5)}x  |  mu2/lam1 = {mp.nstr(mu[1]/lam[0], 5)}x  |  lam2/mu2 = {mp.nstr(lam[1]/mu[1], 5)}x")
    print(f"  Positivity:   min(u1) = {mp.nstr(min(u1_x), 4)} | min(eta_c) = {mp.nstr(min(eta_x), 4)} | u1_dec = {u1_dec}")
    print(f"  Riesz-H3:     nodes(u2) = {n_nodes} (x0/a = {x0_frac:.4f}) | g=cosh/u1 strictly_inc = {strictly_inc} (min dg = {mp.nstr(min_dg, 4)})")
    print(f"                Single-Crossing OK = {single_cross_ok} (margin = {mp.nstr(single_cross_margin, 4)})")
    print(f"  Secular-H3:   ov1/||psi||^2 = {mp.nstr(ov[0]/psi_norm2, 5)} | ov2/||psi||^2 = {mp.nstr(ov[1]/psi_norm2, 5)}")
    print(f"                R_sec = {mp.nstr(R_sec, 6)}  vs.  S_tail = {mp.nstr(S_tail, 6)}  -->  Secular Dominance (S_tail > R_sec) = {secular_dom}")
    print(f"  SMW Kernel:   min K(mu=1e-10) = {mp.nstr(minK_small, 4)}  |  min K(mu=50) = {mp.nstr(minK_large, 4)}")

if __name__ == "__main__":
    print("=== AREA 1: 65-DIGIT TURBO ATTACK ON CONNES' OPEN HYPOTHESIS H3 ===")
    t_all = time.time()
    configs = [
        (2.5,  32, True),   # Below c_* = 3.383 (unconditionally Beurling-Deny!)
        (3.5,  34, False),  # Just above c_* = 3.383
        (5.5,  36, False),  # {2, 3, 5}
        (7.5,  40, False),  # {2, 3, 5, 7}
        (11.5, 48, False),  # {2, 3, 5, 7, 11} (lam1 ~ 10^-42!)
    ]
    for c, N, vq in configs:
        probe_H3(c, N=N, dps=65, verify_quad=vq)
    print(f"\nTotal wall time: {time.time() - t_all:.2f}s")
