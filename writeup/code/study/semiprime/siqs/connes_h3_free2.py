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

def build_free_ops(c, N=36, dps=70, n_gl=80, n_panels=6, check_q=False):
    mp.mp.dps = dps + 16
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
            val = diag_const + C[j] + X[j] + S[j] / (two_a * wj)
            for pi_idx, (u, w) in enumerate(ppows):
                hjj = (1 - u/two_a)*cos_u[pi_idx][j] - sin_u[pi_idx][j]/(two_a*wj)
                val -= w * hjj
        Ac[j, j] = val
        for k in range(j + 1, N):
            wk = omegas[k]
            sgn = 1 if ((j + k) & 1) == 0 else -1
            if j == 0:
                val = (sgn / (rt2 * a * wk)) * S[k]
                for pi_idx, (u, w) in enumerate(ppows):
                    val += w * (sgn / (rt2 * a * wk)) * sin_u[pi_idx][k]
            else:
                denom = a * (wj*wj - wk*wk)
                val = -sgn * (wk * S[k] - wj * S[j]) / denom
                for pi_idx, (u, w) in enumerate(ppows):
                    val -= w * sgn * (wk*sin_u[pi_idx][k] - wj*sin_u[pi_idx][j]) / denom
            Ac[j, k] = Ac[k, j] = val

    if check_q:
        ref = diag_const + mp.quad(lambda x: mp.exp(-2*x)/x - 2*mp.exp(-x/2)*(1 - x/two_a)/(1-mp.exp(-2*x)), [0, two_a])
        print(f"QUAD_ERR = {mp.nstr(abs(ref - (diag_const + C[0] + X[0])), 4)}")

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

def run_probe(c, N, check_q=False):
    t0 = time.time()
    a, omegas, psi, Ac, QWc = build_free_ops(c, N=N, dps=70, check_q=check_q)
    mu, U = mp.eigh(Ac)
    lam, V = mp.eigh(QWc)
    dt = time.time() - t0

    ov_u = [sum(psi[j] * U[j, k] for j in range(N))**2 for k in range(N)]
    ov_e = [sum(psi[j] * V[j, k] for j in range(N))**2 for k in range(N)]

    R_sec = 2 * ov_u[0] / (mu[1] - mu[0])
    S_tail = mp.mpf(1) + sum(2 * ov_u[k] / (mu[k] - mu[1]) for k in range(2, N))
    sec_diff = S_tail - R_sec

    # SMW min K at mu=lam1 vs mu=50
    inv_sq2a = 1 / mp.sqrt(2 * a)
    inv_sqa = 1 / mp.sqrt(a)
    xs_c = [a * mp.mpf(i) / 10 for i in range(11)]
    Phi_c = mp.matrix([[inv_sq2a if j == 0 else mp.cos(omegas[j]*x)*inv_sqa for j in range(N)] for x in xs_c])
    PV = Phi_c * V
    def min_res(shift):
        inv_l = [1 / (lam[k] + shift) for k in range(N)]
        return min(sum(PV[r1, k]*PV[r2, k]*inv_l[k] for k in range(N)) for r1 in range(11) for r2 in range(r1, 11))

    print(f"\n--- c={c} N={N} ({dt:.1f}s) ---")
    print(f"lam1 = {mp.nstr(lam[0], 8)}")
    print(f"mu2  = {mp.nstr(mu[1], 8)}")
    print(f"lam2 = {mp.nstr(lam[1], 8)}")
    print(f"gap21= {mp.nstr(lam[1]/lam[0], 6)}x")
    for k in (2, 3, 4):
        rk = (lam[k-1] - mu[k-1]) / (mu[k-1] - lam[k-2])
        pk = ov_e[k-1] / ov_e[k-2]
        print(f"k={k}: r={mp.nstr(rk, 6)} | p={mp.nstr(pk, 6)}")
    print(f"sec  = {mp.nstr(sec_diff, 6)} (/{mp.nstr(sec_diff/mu[1], 4)}*mu2)")
    print(f"ov2u = {mp.nstr(ov_u[1], 6)}")
    print(f"K_ev = {mp.nstr(min_res(lam[0]), 5)}")
    print(f"K_50 = {mp.nstr(min_res(mp.mpf('50')), 5)}")

if __name__ == "__main__":
    t_all = time.time()
    run_probe(2.5,  30, check_q=True)
    run_probe(3.5,  32)
    run_probe(5.5,  36)
    run_probe(7.5,  40)
    run_probe(11.5, 44)
    run_probe(11.5, 52)
    print(f"\nDONE in {time.time() - t_all:.1f}s")
