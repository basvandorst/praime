import time
import mpmath as mp

def gauss_legendre_nodes(n):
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
        nodes[i] = -x; nodes[n - 1 - i] = x
        weights[i] = weights[n - 1 - i] = w
    return nodes, weights

def build_free_endpoint_ops(c, N=36, dps=65, n_gl=56, n_panels=4):
    """
    Free-endpoint orthonormal even basis on [-a, a]:
      phi_0(x) = 1/sqrt(2a),   phi_j(x) = cos(j*pi*x/a)/sqrt(a)  (j = 1..N-1).
    No artificial Dirichlet zero at x = +/-a -> exponential convergence!
    """
    mp.mp.dps = dps + 15
    a = mp.log(mp.mpf(c)) / 2
    two_a = 2 * a
    omegas = [j * mp.pi / a for j in range(N)]

    gl_x, gl_w = gauss_legendre_nodes(n_gl)
    xs, ws = [], []
    h_pan = two_a / n_panels
    for p_idx in range(n_panels):
        mid = (p_idx + mp.mpf('0.5')) * h_pan
        half = h_pan / 2
        for gx, gw in zip(gl_x, gl_w):
            xs.append(mid + half * gx)
            ws.append(half * gw)

    K_vals = [2 * mp.exp(-x/2) / (1 - mp.exp(-2*x)) for x in xs]
    E_vals = [mp.exp(-2*x) / x for x in xs]
    x_over_2a = [x / two_a for x in xs]

    S = [mp.mpf(0)] * N
    C = [mp.mpf(0)] * N
    X = [mp.mpf(0)] * N
    for k in range(N):
        wk = omegas[k]
        sk = ck = xk = mp.mpf(0)
        for m in range(len(xs)):
            wm, km = ws[m], K_vals[m]
            if k == 0:
                ck += wm * (E_vals[m] - km)
                xk += wm * km * x_over_2a[m]
            else:
                ang = wk * xs[m]
                sv, cv = mp.sin(ang), mp.cos(ang)
                sk += wm * km * sv
                ck += wm * (E_vals[m] - km * cv)
                xk += wm * km * x_over_2a[m] * cv
        S[k], C[k], X[k] = sk, ck, xk

    primes = [2, 3, 5, 7, 11, 13, 17, 19, 23]
    ppows = []
    for p in primes:
        m = 1
        while p**m <= c:
            ppows.append((m * mp.log(p), 2 * mp.log(p) / mp.power(p, mp.mpf(m)/2)))
            m += 1
    sin_u = [[mp.sin(omegas[k] * u) for k in range(N)] for u, _ in ppows]
    cos_u = [[mp.cos(omegas[k] * u) for k in range(N)] for u, _ in ppows]

    Ac = mp.matrix(N, N)
    diag_const = mp.e1(4*a) - mp.log(mp.pi)
    rt2 = mp.sqrt(2)

    for j in range(N):
        wj = omegas[j]
        if j == 0:
            val = diag_const + C[0] + X[0]
            for u, w in ppows:
                val -= w * (1 - u / two_a)
        else:
            # Note MINUS sign on sin(w_j x)/(2a w_j) for free-endpoint cos(j pi x / a)!
            val = diag_const + C[j] + X[j] + S[j] / (two_a * wj)
            for pi_idx, (u, w) in enumerate(ppows):
                hjj = (1 - u/two_a) * cos_u[pi_idx][j] - sin_u[pi_idx][j] / (two_a * wj)
                val -= w * hjj
        Ac[j, j] = val

        for k in range(j + 1, N):
            wk = omegas[k]
            sgn = 1 if ((j + k) & 1) == 0 else -1
            if j == 0:
                val = (sgn / (rt2 * a * wk)) * S[k]
                for pi_idx, (u, w) in enumerate(ppows):
                    h0k = -(sgn / (rt2 * a * wk)) * sin_u[pi_idx][k]
                    val -= w * h0k
            else:
                denom = a * (wj*wj - wk*wk)
                val = -sgn * (wk * S[k] - wj * S[j]) / denom
                for pi_idx, (u, w) in enumerate(ppows):
                    hjk = sgn * (wk * sin_u[pi_idx][k] - wj * sin_u[pi_idx][j]) / denom
                    val -= w * hjk
            Ac[j, k] = Ac[k, j] = val

    # psi_pole(x) = cosh(x/2) in free-endpoint basis
    psi = mp.matrix(N, 1)
    sh_a2 = mp.sinh(a / 2)
    psi[0] = 4 * sh_a2 / mp.sqrt(two_a)
    inv_sqa = 1 / mp.sqrt(a)
    for j in range(1, N):
        wj = omegas[j]
        sgn = 1 if (j & 1) == 0 else -1
        psi[j] = sgn * sh_a2 * inv_sqa / (mp.mpf('0.25') + wj*wj)

    QWc = Ac + 2 * (psi * psi.T)
    mp.mp.dps = dps
    return a, omegas, psi, Ac, QWc

def analyze_free_H3(c, N=36, dps=65):
    t0 = time.time()
    a, omegas, psi, Ac, QWc = build_free_endpoint_ops(c, N=N, dps=dps)
    mu, U = mp.eigh(Ac)
    lam, V = mp.eigh(QWc)
    dt = time.time() - t0

    # Exact overlaps with psi_pole in BOTH eigenbases!
    psi_norm2_exact = a + mp.sinh(a)
    psi_norm2_basis = sum(psi[j]**2 for j in range(N))
    ov_u = [sum(psi[j] * U[j, k] for j in range(N))**2 for k in range(N)]
    ov_e = [sum(psi[j] * V[j, k] for j in range(N))**2 for k in range(N)]

    # Exact Secular Dominance difference S_tail - R_sec at mu2
    R_sec = 2 * ov_u[0] / (mu[1] - mu[0])
    S_tail = mp.mpf(1) + sum(2 * ov_u[k] / (mu[k] - mu[1]) for k in range(2, N))
    sec_diff = S_tail - R_sec

    # Inverse Secular Ratio Law checks for k = 2 and k = 3!
    lhs_k2 = (lam[1] - mu[1]) / (mu[1] - lam[0])
    rhs_k2 = ov_e[1] / ov_e[0]
    lhs_k3 = (lam[2] - mu[2]) / (mu[2] - lam[1])
    rhs_k3 = ov_e[2] / ov_e[1]

    # Evaluate u1, u2, eta_c on [0, a] INCLUDING endpoint x = a!
    M_g = 100
    xs = [a * mp.mpf(i) / M_g for i in range(M_g + 1)]
    inv_sq2a = 1 / mp.sqrt(2 * a)
    inv_sqa = 1 / mp.sqrt(a)
    def eval_f(vec):
        out = []
        for x in xs:
            s = vec[0] * inv_sq2a
            for j in range(1, N):
                s += vec[j] * mp.cos(omegas[j] * x) * inv_sqa
            out.append(s)
        return out

    u1_x = eval_f([U[j, 0] for j in range(N)])
    if u1_x[0] < 0: u1_x = [-v for v in u1_x]
    u2_x = eval_f([U[j, 1] for j in range(N)])
    if u2_x[0] < 0: u2_x = [-v for v in u2_x]
    eta_x = eval_f([V[j, 0] for j in range(N)])
    if eta_x[0] < 0: eta_x = [-v for v in eta_x]
    nodes_u2 = [i for i in range(M_g) if u2_x[i] * u2_x[i+1] <= 0]

    # True eventual positivity at mu = lam1 vs large mu = 50
    xs_c = [a * mp.mpf(i) / 10 for i in range(11)]
    Phi_c = mp.matrix([[inv_sq2a if j == 0 else mp.cos(omegas[j]*x)*inv_sqa for j in range(N)] for x in xs_c])
    PV = Phi_c * V
    def min_res(shift):
        inv_l = [1 / (lam[k] + shift) for k in range(N)]
        return min(sum(PV[r1, k]*PV[r2, k]*inv_l[k] for k in range(N)) for r1 in range(11) for r2 in range(r1, 11))

    minK_ev = min_res(lam[0])
    minK_hi = min_res(mp.mpf('50'))

    print(f"\n================ FREE-ENDPOINT c = {c} (N={N}, {dt:.2f}s) ================")
    print(f"  Parseval err: {mp.nstr(abs(psi_norm2_exact - psi_norm2_basis), 4)}")
    print(f"  Spectrum:     lam1 = {mp.nstr(lam[0], 10)} | mu2 = {mp.nstr(mu[1], 10)} | lam2 = {mp.nstr(lam[1], 10)}")
    print(f"  Gaps:         lam2/lam1 = {mp.nstr(lam[1]/lam[0], 6)}x  |  lam2/mu2 = {mp.nstr(lam[1]/mu[1], 7)}")
    print(f"  NEW LAW k=2:  (lam2-mu2)/(mu2-lam1) = {mp.nstr(lhs_k2, 7)}  vs.  |<psi,eta2>/<psi,eta1>|^2 = {mp.nstr(rhs_k2, 7)}")
    print(f"  NEW LAW k=3:  (lam3-mu3)/(mu3-lam2) = {mp.nstr(lhs_k3, 7)}  vs.  |<psi,eta3>/<psi,eta2>|^2 = {mp.nstr(rhs_k3, 7)}")
    print(f"  Secular H3:   S_tail - R_sec = {mp.nstr(sec_diff, 6)}  |  ov2(u2) = {mp.nstr(ov_u[1], 6)}")
    print(f"  Shapes:       u1(a)/u1(0) = {mp.nstr(u1_x[-1]/u1_x[0], 5)} (cosh={mp.nstr(mp.cosh(a/2), 5)}) | eta(a)/eta(0) = {mp.nstr(eta_x[-1]/eta_x[0], 5)} | min(eta) = {mp.nstr(min(eta_x), 4)}")
    print(f"  Nodes(u2):    {len(nodes_u2)} (x0/a = {float(xs[nodes_u2[0]]/a):.4f})" if nodes_u2 else "  Nodes(u2):    0")
    print(f"  Eventual Pos: min K(mu=lam1) = {mp.nstr(minK_ev, 5)}  |  min K(mu=50) = {mp.nstr(minK_hi, 5)}")

if __name__ == "__main__":
    print("=== FREE-ENDPOINT 65-DIGIT H3 BREAKTHROUGH PROBE ===")
    t_all = time.time()
    for c, N in [(2.5, 28), (3.5, 30), (5.5, 34), (7.5, 38), (11.5, 42), (11.5, 50)]:
        analyze_free_H3(c, N=N, dps=65)
    print(f"\nTotal wall time: {time.time() - t_all:.2f}s")
