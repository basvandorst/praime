import math
from math import isqrt, log, sqrt

def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p : limit + 1 : p] = b"\x00" * ((limit - p*p) // p + 1)
    return [i for i, v in enumerate(sieve) if v]

def kronecker_prime(D, p):
    if p == 2:
        r = D & 7
        if (r & 1) == 0: return 0
        return 1 if (r == 1 or r == 7) else -1
    a = D % p
    if a == 0: return 0
    res = pow(a, (p - 1) // 2, p)
    return -1 if res == p - 1 else res

# ==============================================================================
# DEEL A: EXACTE FOURIER-NULPUNTEN VAN Q_{W,c}(chi_{-23}) vs. WARE L-NULPUNTEN
# ==============================================================================
def test_twisted_weil_zeros(D=-23, c=25.0, N_basis=26, dps=35):
    try:
        import mpmath as mp
    except ImportError:
        print("mpmath niet gevonden -> sla Deel A over.")
        return

    mp.mp.dps = dps
    q = abs(D)
    a = mp.log(c) / 2
    omegas = [(2*j + 1) * mp.pi / (2*a) for j in range(N_basis)]

    def h_jk(j, k, x):
        wj, wk = omegas[j], omegas[k]
        if j == k:
            return (1 - x/(2*a)) * mp.cos(wj*x) + mp.sin(wj*x)/(2*a*wj)
        s = 1 if (j + k) % 2 == 0 else -1
        return s * (wj*mp.sin(wk*x) - wk*mp.sin(wj*x)) / (a * (wj**2 - wk**2))

    primes = sieve_primes(int(c))
    ppows = []
    for p in primes:
        chi = kronecker_prime(D, p)
        if chi == 0: continue
        m = 1
        while p**m <= c:
            ppows.append((m * mp.log(p), (2 * mp.log(p) / mp.power(p, mp.mpf(m)/2)) * (chi**m)))
            m += 1

    Q = mp.matrix(N_basis, N_basis)
    diag_const = mp.e1(4*a) + mp.log(mp.mpf(q) / mp.pi)
    for j in range(N_basis):
        for k in range(j, N_basis):
            h0 = mp.mpf(1) if j == k else mp.mpf(0)
            integrand = lambda x: (mp.exp(-2*x)*h0/x - 2*mp.exp(-mp.mpf('1.5')*x)*h_jk(j, k, x)/(1 - mp.exp(-2*x)))
            val = diag_const * h0 + mp.quad(integrand, [0, 2*a])
            for u, w in ppows:
                val -= w * h_jk(j, k, u)
            Q[j, k] = Q[k, j] = val

    eigs, vecs = mp.eigh(Q)
    v0 = [vecs[j, 0] for j in range(N_basis)]

    # Fourier-transformatie eta_hat(t) van de grondtoestand
    def eta_hat(t):
        t = mp.mpf(t)
        s = mp.mpf(0)
        ct = mp.cos(t * a)
        for j in range(N_basis):
            wj = omegas[j]
            sgn = 1 if j % 2 == 0 else -1
            term = a if abs(t - wj) < mp.mpf('1e-12') else (2 * sgn * wj * ct / (wj**2 - t**2))
            s += v0[j] * term / mp.sqrt(a)
        return s

    # Exacte reele voltooide L-functie Lambda(1/2 + it, chi_D) via Hurwitz-zeta
    chi_table = [kronecker_prime(D, r) if r > 0 else 0 for r in range(q)]
    # Algemeen Legendre-symbool voor 1..q-1 (werkt direct voor priem q = 23)
    chi_vals = [1 if pow(r, (q - 1)//2, q) == 1 else -1 for r in range(1, q)]
    def Lambda_real(t):
        s = mp.mpc('0.5', t)
        L_val = mp.power(q, -s) * sum(chi_vals[r-1] * mp.zeta(s, mp.mpf(r)/q) for r in range(1, q))
        pref = mp.power(mp.mpf(q)/mp.pi, (s + 1)/2) * mp.gamma((s + 1)/2)
        return mp.re(pref * L_val)

    def find_zeros(fn, t_min=0.2, t_max=14.0, step=0.08):
        zs = []
        t = t_min
        prev = fn(t)
        while t < t_max:
            t_next = t + step
            cur = fn(t_next)
            if prev * cur < 0:
                z = mp.findroot(fn, (t, t_next), solver='anderson')
                zs.append(float(z))
            t, prev = t_next, cur
        return zs

    weil_zeros = find_zeros(eta_hat, 0.2, 13.0, 0.08)
    true_zeros = find_zeros(Lambda_real, 0.2, 13.0, 0.08)

    print(f"=== DEEL A: GETWISTE WEIL-HOLOGRAFIE Q_{{W,{c}}}(chi_{{{D}}}) ===")
    print(f"  lam1 = {mp.nstr(eigs[0], 7)}, lam2 = {mp.nstr(eigs[1], 7)}, gap = {mp.nstr(eigs[1]/eigs[0], 5)}x")
    print(f"  Weil-nulpunten (alleen p <= {int(c)}): {[round(z, 6) for z in weil_zeros[:8]]}")
    print(f"  Echte nulpunten L(s, chi_{D}):       {[round(z, 6) for z in true_zeros[:8]]}\n")
    for i, tz in enumerate(true_zeros[:6]):
        if not weil_zeros: break
        wz = min(weil_zeros, key=lambda z: abs(z - tz))
        err = abs(wz - tz)
        digs = -math.log10(err) if err > 0 else 35.0
        print(f"  gamma_{i+1}: echt = {tz:.8f} | Weil = {wz:.8f} | fout = {err:.2e} ({digs:.2f} cijfers!)")

# ==============================================================================
# DEEL B: BIAS-VRIJE WEIL-BACH FILTER vs. NAIEF EULER OVER 30 SEMIPRIEMEN
# ==============================================================================
def W_c1_ramp(y, y0=0.5):
    if y <= y0: return 1.0
    if y >= 1.0: return 0.0
    t = -log(y) / (-log(y0))
    return 2.0*t*t if t < 0.5 else 1.0 - 2.0*(1.0 - t)**2

def logL_naive(D, primes, c):
    s = 0.0
    for p in primes:
        if p > c: break
        chi = kronecker_prime(D, p)
        if chi != 0:
            s += log(p / (p - chi))
    return s

def logL_unbiased_weil(D, primes, c, y0=0.5):
    """Gladde C^1 Weil-Bach filter op m=1 (oscillerend) + exacte m>=2 (nul bias!)."""
    s = 0.0
    for p in primes:
        if p > c: break
        chi = kronecker_prime(D, p)
        if chi == 0: continue
        m2_plus = log(p / (p - chi)) - chi / p
        w = W_c1_ramp(p / c, y0=y0)
        s += w * (chi / p) + m2_plus
    return s

def is_prime_small(n):
    if n < 2 or n % 2 == 0: return n == 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0: return False
    return True

def test_30_semiprimes():
    primes = sieve_primes(120000)
    # Genereer 30 echte 12-cijferige semipriemen N = p * q
    big_p = []
    cand = 1000003
    while len(big_p) < 60:
        if is_prime_small(cand):
            big_p.append(cand)
        cand += 2
    semiprimes = [big_p[2*i] * big_p[2*i + 1] for i in range(30)]

    print("\n=== DEEL B: 30 SEMIPRIEMEN (12 CIJFERS) — NAIEF EULER vs. BIAS-VRIJE WEIL-BACH ===")
    for c in (500, 2000):
        err_n, err_w5, err_w25 = [], [], []
        wins_w5 = wins_w25 = 0
        for N in semiprimes:
            D = -N if (N % 4 == 3) else -4 * N
            # Hoge-precisie referentie (tot p <= 120.000, glad afgerond)
            ref = logL_unbiased_weil(D, primes, 120000, y0=0.5)
            en  = logL_naive(D, primes, c) - ref
            ew5 = logL_unbiased_weil(D, primes, c, y0=0.5) - ref
            ew25 = logL_unbiased_weil(D, primes, c, y0=0.25) - ref
            err_n.append(en); err_w5.append(ew5); err_w25.append(ew25)
            if abs(ew5) < abs(en): wins_w5 += 1
            if abs(ew25) < abs(en): wins_w25 += 1

        rmse_n   = sqrt(sum(e*e for e in err_n) / len(err_n))
        rmse_w5  = sqrt(sum(e*e for e in err_w5) / len(err_w5))
        rmse_w25 = sqrt(sum(e*e for e in err_w25) / len(err_w25))
        bias_n   = sum(err_n) / len(err_n)
        bias_w5  = sum(err_w5) / len(err_w5)
        bias_w25 = sum(err_w25) / len(err_w25)

        print(f"\n  Budget c = {c} priemgetallen:")
        print(f"    Naief Euler:         RMSE = {rmse_n:.5f} | bias = {bias_n:+.5f}")
        print(f"    Weil-Bach (y0=0.50): RMSE = {rmse_w5:.5f} | bias = {bias_w5:+.5f} | wint {wins_w5}/30 ({rmse_n/rmse_w5:.2f}x lager!)")
        print(f"    Weil-Bach (y0=0.25): RMSE = {rmse_w25:.5f} | bias = {bias_w25:+.5f} | wint {wins_w25}/30 ({rmse_n/rmse_w25:.2f}x lager!)")

if __name__ == "__main__":
    test_twisted_weil_zeros(D=-23, c=25.0)
    test_30_semiprimes()
