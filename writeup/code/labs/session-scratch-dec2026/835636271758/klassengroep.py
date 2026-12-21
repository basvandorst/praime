import math
import time
from math import gcd, isqrt, log, pi, sqrt, exp

# ==============================================================================
# 1. GETALTHEORIE & KRONECKER-SYMBOOL
# ==============================================================================
def sieve_primes(limit):
    if limit < 2:
        return []
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p : limit + 1 : p] = b"\x00" * ((limit - p*p) // p + 1)
    return [i for i, v in enumerate(sieve) if v]

def kronecker_prime(D, p):
    """Exact Kronecker-symbool (D / p) voor priemgetal p."""
    if p == 2:
        r = D & 7
        if (r & 1) == 0:
            return 0
        return 1 if (r == 1 or r == 7) else -1
    a = D % p
    if a == 0:
        return 0
    res = pow(a, (p - 1) // 2, p)
    return -1 if res == p - 1 else res

def tonelli_shanks(n, p):
    """Vindt r met r^2 = n (mod p) voor oneven priem p en (n/p) = 1."""
    n %= p
    if n == 0:
        return 0
    if p % 4 == 3:
        return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while (q & 1) == 0:
        q >>= 1
        s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1:
        z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1:
            tmp = (tmp * tmp) % p
            i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i
        c = (b * b) % p
        t = (t * c) % p
        r = (r * b) % p
    return r

def egcd(a, b):
    old_r, r = a, b
    old_s, s = 1, 0
    old_t, t = 0, 1
    while r != 0:
        q = old_r // r
        old_r, r = r, old_r - q * r
        old_s, s = s, old_s - q * s
        old_t, t = t, old_t - q * t
    if old_r < 0:
        old_r, old_s, old_t = -old_r, -old_s, -old_t
    return old_r, old_s, old_t

# ==============================================================================
# 2. KLASSENGETAL-SCHATTERS: NAIEF EULER-PRODUCT vs. GLADDE WEIL-BACH W2-FILTER
# ==============================================================================
def W2_weight(y):
    """Exacte 2e-orde gladde Weil-Bach-kern op (0, 1]: 1 op (0, 1/4], C^1 op [1/4, 1]."""
    if y >= 1.0:
        return 0.0
    if y <= 0.25:
        return 1.0
    t = -log(y) / log(2.0)  # t in (0, 2)
    if t < 1.0:
        return 0.5 * t * t
    return 1.0 - 0.5 * (2.0 - t) * (2.0 - t)

def estimate_h_naive(D, primes, c):
    """Standaard afgeknot Euler-product tot priem c."""
    prod = 1.0
    for p in primes:
        if p > c:
            break
        chi = kronecker_prime(D, p)
        if chi != 0:
            prod *= p / (p - chi)
    return int(round((sqrt(-D) / pi) * prod))

def estimate_h_weil_W2(D, primes, c):
    """Gladde Weil-Bach W2-filter op ln L(1, chi_D) met exact hetzelfde budget c."""
    logL = 0.0
    for p in primes:
        if p > c:
            break
        chi = kronecker_prime(D, p)
        if chi == 0:
            continue
        pm = p
        m = 1
        chi_m = chi
        while pm <= c:
            w = W2_weight(pm / c)
            if w > 0.0:
                logL += w * chi_m / (m * pm)
            pm *= p
            m += 1
            chi_m *= chi
    return int(round((sqrt(-D) / pi) * exp(logL)))

# ==============================================================================
# 3. BINAIRE KWADRATISCHE VORMEN: GAUSS-COMPOSITIE & LAGRANGE-REDUCTIE
# ==============================================================================
def reduce_form(a, b, c, D):
    while True:
        if a > c or (a == c and b < 0):
            a, b, c = c, -b, a
        if -a < b <= a:
            if a < c or (a == c and b >= 0):
                return (a, b, c)
        else:
            b_new = ((b + a) % (2 * a)) - a
            if b_new == -a:
                b_new = a
            c = (b_new * b_new - D) // (4 * a)
            b = b_new

def identity_form(D):
    if (D & 3) == 1:
        return (1, 1, (1 - D) // 4)
    return (1, 0, -D // 4)

def inv_form(f, D):
    a, b, c = f
    return reduce_form(a, -b, c, D)

def compose(f1, f2, D):
    a1, b1, c1 = f1
    a2, b2, c2 = f2
    s = (b1 + b2) // 2
    n = (b2 - b1) // 2
    d1, y1, x1 = egcd(a2, a1)
    d, y2, x2 = egcd(s, d1)
    v1 = a1 // d
    v2 = a2 // d
    a3 = v1 * v2
    r = (-x2 * y1 * n - y2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    c3 = (b3 * b3 - D) // (4 * a3)
    return reduce_form(a3, b3, c3, D)

def pow_form(f, e, D):
    if e < 0:
        f = inv_form(f, D)
        e = -e
    res = identity_form(D)
    base = f
    while e > 0:
        if e & 1:
            res = compose(res, base, D)
        base = compose(base, base, D)
        e >>= 1
    return res

def prime_form(p, D):
    r = tonelli_shanks(D, p)
    if ((r - D) & 1) != 0:
        r = p - r
    c = (r * r - D) // (4 * p)
    return reduce_form(p, r, c, D)

def factor_from_ambiguous(f, N):
    """Haalt factor van N uit een niet-triviale ambigue vorm (orde 2)."""
    a, b, c = f
    for cand in (a, c, 2 * a - b, 2 * a + b):
        g = gcd(abs(cand), N)
        if 1 < g < N:
            return g
    return None

# ==============================================================================
# 4. SHANKS KLASSENGROEP-FACTORING (BSGS GECENTREERD OP h_est)
# ==============================================================================
def shanks_factor_with_estimate(N, h_est, primes, B=None):
    D = -N if (N % 4 == 3) else -4 * N
    id_f = identity_form(D)

    # Kies stapgrootte B ~ sqrt(verwachte fout)
    if B is None:
        B = max(32, isqrt(max(1, h_est // 20)))

    total_ops = 0
    for p in primes:
        if p == 2 or kronecker_prime(D, p) != 1:
            continue
        g = prime_form(p, D)
        if g == id_f:
            continue

        # Baby steps: g^0 .. g^{B-1}
        baby = {}
        cur = id_f
        for j in range(B):
            if cur not in baby:
                baby[cur] = j
            cur = compose(cur, g, D)
            total_ops += 1

        G = cur                 # g^B
        G_inv = inv_form(G, D)  # g^{-B}
        base = pow_form(g, h_est, D)
        total_ops += int(log(max(2, h_est), 2)) * 2

        # Giant steps symmetrisch rond h_est (h_est + kB en h_est - kB)
        cur_pos = base
        cur_neg = base
        E = None
        max_k = max(50, (h_est // B) + 5)
        for k in range(max_k):
            if cur_pos in baby:
                cand = h_est + k * B - baby[cur_pos]
                if cand > 0:
                    E = cand
                    break
            if k > 0 and cur_neg in baby:
                cand = h_est - k * B - baby[cur_neg]
                if cand > 0:
                    E = cand
                    break
            cur_pos = compose(cur_pos, G, D)
            cur_neg = compose(cur_neg, G_inv, D)
            total_ops += 2

        if E is None:
            continue

        # Strip factoren 2 uit E om een orde-2 (ambigue) vorm te raken!
        m = E
        s = 0
        while (m & 1) == 0:
            m >>= 1
            s += 1
        x = pow_form(g, m, D)
        total_ops += int(log(max(2, m), 2)) * 2
        if x == id_f:
            continue
        for _ in range(s):
            nxt = compose(x, x, D)
            total_ops += 1
            if nxt == id_f:
                fac = factor_from_ambiguous(x, N)
                if fac is not None:
                    return fac, N // fac, E, total_ops
                break
            x = nxt
    return None, None, None, total_ops

# ==============================================================================
# 5. LIVE BENCHMARK: NAIEF EULER vs. WEIL-BACH W2 OP ECHTE SEMIPRIEMEN
# ==============================================================================
def run_benchmark():
    c_budget = 2500
    primes = sieve_primes(max(5000, c_budget))

    # Semipriemen van 10 tot 13 cijfers (p * q)
    tests = [
        ("10-cijferig", 100003 * 100019),
        ("11-cijferig", 316227 * 316259),
        ("12-cijferig", 1000003 * 1000033),
        ("13-cijferig", 3162277 * 3162319),
    ]

    print(f"=== KLASSENGROEP-FACTORING BENCHMARK (priem-budget c = {c_budget}) ===\n")
    for label, N in tests:
        D = -N if (N % 4 == 3) else -4 * N
        h_naive = estimate_h_naive(D, primes, c_budget)
        h_weil  = estimate_h_weil_W2(D, primes, c_budget)

        # Vaste B zodat het aantal giant-steps puur de schattingsnauwkeurigheid meet
        B = max(32, isqrt(max(1, h_weil // 40)))

        t0 = time.time()
        p1, q1, E1, ops_naive = shanks_factor_with_estimate(N, h_naive, primes, B=B)
        dt1 = time.time() - t0

        t0 = time.time()
        p2, q2, E2, ops_weil = shanks_factor_with_estimate(N, h_weil, primes, B=B)
        dt2 = time.time() - t0

        assert p1 * q1 == N and p2 * q2 == N, "Factoring mismatch!"
        err_naive = abs(h_naive - E2) / E2 * 100 if E2 else 0
        err_weil  = abs(h_weil  - E2) / E2 * 100 if E2 else 0

        print(f"[{label}] N = {N}  =  {p2} * {q2}")
        print(f"  Naief Euler: h* = {h_naive:8d} | groeps-ops = {ops_naive:6d} | tijd = {dt1:.4f}s")
        print(f"  Weil-Bach W2: h* = {h_weil:8d} | groeps-ops = {ops_weil:6d} | tijd = {dt2:.4f}s")
        print(f"  -> Versnelling groeps-ops: {ops_naive / max(1, ops_weil):.2f}x\n")

# ==============================================================================
# 6. OPTIONEEL: EXACTE GETWISTE WEIL-OPERATOR Q_{W,c}(chi_D) (vereist mpmath)
# ==============================================================================
def run_twisted_weil_probe(D=-23, c=25.0, N_basis=24, dps=35):
    try:
        import mpmath as mp
    except ImportError:
        print("(mpmath niet geinstalleerd -> sla Q_{W,c}(chi_D) spectrale probe over.)")
        return
    mp.mp.dps = dps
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
        if chi == 0:
            continue
        m = 1
        while p**m <= c:
            ppows.append((m * mp.log(p), (2 * mp.log(p) / mp.power(p, mp.mpf(m)/2)) * (chi**m)))
            m += 1

    Q = mp.matrix(N_basis, N_basis)
    diag_const = mp.e1(4*a) + mp.log(abs(D) / mp.pi)
    for j in range(N_basis):
        for k in range(j, N_basis):
            h0 = mp.mpf(1) if j == k else mp.mpf(0)
            # Exacte oneven-karakter kern: e^{-3x/2} in plaats van e^{-x/2}!
            integrand = lambda x: (mp.exp(-2*x)*h0/x - 2*mp.exp(-mp.mpf('1.5')*x)*h_jk(j, k, x)/(1 - mp.exp(-2*x)))
            val = diag_const * h0 + mp.quad(integrand, [0, 2*a])
            for u, w in ppows:
                val -= w * h_jk(j, k, u)
            Q[j, k] = Q[k, j] = val

    eigs, vecs = mp.eigh(Q)
    print(f"=== EXACTE GETWISTE WEIL-OPERATOR Q_{{W,{c}}}(chi_{{{D}}}) ===")
    print(f"  Laagste eigenwaarden: lam1 = {mp.nstr(eigs[0], 8)}, lam2 = {mp.nstr(eigs[1], 8)}")
    print(f"  (Verwachte 1e nulpunt van L(s, chi_-23): gamma_1 ~ 2.5093745)")

if __name__ == "__main__":
    run_benchmark()
    run_twisted_weil_probe()
