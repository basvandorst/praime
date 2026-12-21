import math
import time
import random
from decimal import Decimal, getcontext
from math import gcd, isqrt, log, log2, sqrt

# ==============================================================================
# GEDEELDE HULPFUNCTIES (PRIEMEN, MILLER-RABIN, TONELLI-SHANKS, KRONECKER)
# ==============================================================================
def is_probable_prime(n):
    if n < 2: return False
    small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in small:
        if n == p: return True
        if n % p == 0: return False
    d, s = n - 1, 0
    while (d & 1) == 0:
        d >>= 1
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n: break
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1: break
        else:
            return False
    return True

def next_prime(n):
    if n <= 2: return 2
    if (n & 1) == 0: n += 1
    while not is_probable_prime(n):
        n += 2
    return n

def rand_prime(bits, rng):
    while True:
        cand = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_probable_prime(cand):
            return cand

def sieve_primes(limit):
    sieve = bytearray(b"\x01") * (limit + 1)
    sieve[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            sieve[p*p : limit + 1 : p] = b"\x00" * ((limit - p*p) // p + 1)
    return [i for i, v in enumerate(sieve) if v]

def legendre(a, p):
    a %= p
    if a == 0: return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r

def tonelli_shanks(n, p):
    n %= p
    if n == 0: return 0
    if p == 2: return n
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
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

def icbrt(n):
    x = int(round(n ** (1.0 / 3.0)))
    while (x + 1) ** 3 <= n: x += 1
    while x ** 3 > n: x -= 1
    return x

# ==============================================================================
# SPOOR 1: STERN-BROCOT CONVEXE-ROMP KRAKER (100% DETERMINISTISCH, 0 RAM)
# ==============================================================================
def stern_brocot_hull_factor(N, mode="PQ"):
    if mode == "PQ":
        x_min = icbrt(N)
        x = isqrt(N)
        y = (N + x - 1) // x
        above_or_on = lambda ux, uy: ux * uy >= N
        is_hit = lambda ux, uy: ux * uy == N
        steeper = lambda xm, ldx, ldy: N * ldx >= ldy * xm * xm
    else:
        x_min = isqrt(isqrt(N))
        x = isqrt(N)
        y = (N + x * x - 1) // (x * x)
        above_or_on = lambda ux, uy: ux * ux * uy >= N
        is_hit = lambda ux, uy: ux * ux * uy == N
        steeper = lambda xm, ldx, ldy: 2 * N * ldx >= ldy * xm * xm * xm

    steps = 0
    if is_hit(x, y) and 1 < x < N:
        return x, 1

    stk = [(0, 1)]
    v = (1, 0)
    while x > x_min:
        while x > v[0] and above_or_on(x - v[0], y + v[1]):
            x -= v[0]
            y += v[1]
            steps += 1
            if is_hit(x, y) and 1 < x < N:
                return x, steps
        if x <= x_min:
            break
        r = v
        while stk and not above_or_on(x - stk[-1][0], y + stk[-1][1]):
            r = stk.pop()
        l = stk.pop()
        while True:
            m = (l[0] + r[0], l[1] + r[1])
            steps += 1
            if x > m[0] and above_or_on(x - m[0], y + m[1]):
                stk.append(l)
                l = m
            else:
                if x <= m[0] or steeper(x - m[0], l[0], l[1]):
                    break
                r = m
        v = l

    for d in range(2, x_min + 1):
        steps += 1
        if (mode == "PQ" and N % d == 0) or (mode == "P2Q" and N % (d * d) == 0):
            return d, steps
    return None, steps

def run_spoor_1():
    print("=========================================================================")
    print("SPOOR 1: STERN-BROCOT CONVEXE-ROMP KRAKER (100% DETERMINISTISCH, 0 RAM)")
    print("=========================================================================")
    for label, p, q in [
        ("10-cijferig PQ", 61001, 163933),
        ("12-cijferig PQ", 700001, 1428577),
    ]:
        N = p * q
        t0 = time.time()
        fac, steps = stern_brocot_hull_factor(N, mode="PQ")
        dt = time.time() - t0
        trial_steps = p // 2
        assert fac == p or fac == q
        print(f"  [1A {label}] N = {N} = {p} * {q}")
        print(f"     Stern-Brocot romp: {steps:8d} stappen ({dt:.4f}s) | Klassiek proefdelen: {trial_steps:8d} -> {trial_steps/steps:.1f}x minder stappen!")

    for label, p, q in [
        ("15-cijferig P2Q", 100003, 100019),
        ("18-cijferig P2Q", 1000003, 1000033),
    ]:
        N = p * p * q
        t0 = time.time()
        fac, steps = stern_brocot_hull_factor(N, mode="P2Q")
        dt = time.time() - t0
        trial_steps = p // 2
        assert fac == p
        print(f"  [1B {label}] N = {N} = {p}^2 * {q}")
        print(f"     Stern-Brocot P2Q:  {steps:8d} stappen ({dt:.4f}s) | Klassiek proefdelen: {trial_steps:8d} -> {trial_steps/steps:.1f}x minder stappen!")

# ==============================================================================
# SPOOR 2: AREA 3 LLL-ROOSTERKRAKER
# ==============================================================================
def lll_decimal(basis, delta=Decimal("0.99")):
    n = len(basis)
    m = len(basis[0])
    B = [list(row) for row in basis]

    def recompute_gs(up_to=n):
        B_star = [[Decimal(0)] * m for _ in range(n)]
        mu = [[Decimal(0)] * n for _ in range(n)]
        B_norm = [Decimal(0)] * n
        for i in range(n):
            v = [Decimal(x) for x in B[i]]
            for j in range(i):
                if B_norm[j] == 0: continue
                dot = sum(v[c] * B_star[j][c] for c in range(m))
                mu[i][j] = dot / B_norm[j]
                for c in range(m):
                    v[c] -= mu[i][j] * B_star[j][c]
            B_star[i] = v
            B_norm[i] = sum(x * x for x in v)
        return B_star, mu, B_norm

    B_star, mu, B_norm = recompute_gs()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Decimal("0.5"):
                q = int(mu[k][j].to_integral_value())
                if q != 0:
                    for c in range(m):
                        B[k][c] -= q * B[j][c]
                    B_star, mu, B_norm = recompute_gs()
        if B_norm[k] >= (delta - mu[k][k - 1] ** 2) * B_norm[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            B_star, mu, B_norm = recompute_gs()
            k = max(k - 1, 1)
    return B

def poly_eval(poly, x):
    acc = 0
    for c in reversed(poly):
        acc = acc * x + c
    return acc

def poly_deriv(poly):
    return [i * poly[i] for i in range(1, len(poly))]

def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, ca in enumerate(a):
        for j, cb in enumerate(b):
            res[i + j] += ca * cb
    return res

def find_int_roots_in_range(poly, lo, hi):
    while len(poly) > 1 and poly[-1] == 0:
        poly = poly[:-1]
    deg = len(poly) - 1
    if deg <= 0:
        return []
    if deg == 1:
        a, b = poly[1], poly[0]
        r = -b // a
        return [x for x in (r - 1, r, r + 1) if lo <= x <= hi and poly_eval(poly, x) == 0]
    crit = sorted(set([lo, hi] + find_sign_change_points(poly_deriv(poly), lo, hi)))
    roots = set()
    for c in crit:
        if poly_eval(poly, c) == 0:
            roots.add(c)
    for i in range(len(crit) - 1):
        L, R = crit[i], crit[i + 1]
        if R <= L + 1: continue
        vL, vR = poly_eval(poly, L), poly_eval(poly, R)
        if vL == 0: roots.add(L); continue
        if vR == 0: roots.add(R); continue
        if (vL < 0 < vR) or (vR < 0 < vL):
            a_pt, b_pt, va = L, R, vL
            while b_pt - a_pt > 1:
                mid = (a_pt + b_pt) // 2
                vm = poly_eval(poly, mid)
                if vm == 0:
                    roots.add(mid)
                    break
                if (va < 0 < vm) or (vm < 0 < va):
                    b_pt = mid
                else:
                    a_pt, va = mid, vm
    return sorted(roots)

def find_sign_change_points(poly, lo, hi):
    while len(poly) > 1 and poly[-1] == 0:
        poly = poly[:-1]
    deg = len(poly) - 1
    if deg <= 0:
        return []
    if deg == 1:
        r = -poly[0] // poly[1]
        return [x for x in (r, r + 1) if lo <= x <= hi]
    crit = sorted(set([lo, hi] + find_sign_change_points(poly_deriv(poly), lo, hi)))
    pts = list(crit)
    for i in range(len(crit) - 1):
        L, R = crit[i], crit[i + 1]
        if R <= L + 1: continue
        vL, vR = poly_eval(poly, L), poly_eval(poly, R)
        if (vL < 0 < vR) or (vR < 0 < vL):
            a_pt, b_pt, va = L, R, vL
            while b_pt - a_pt > 1:
                mid = (a_pt + b_pt) // 2
                vm = poly_eval(poly, mid)
                if vm == 0:
                    a_pt = b_pt = mid
                    break
                if (va < 0 < vm) or (vm < 0 < va):
                    b_pt = mid
                else:
                    a_pt, va = mid, vm
            pts.extend([a_pt, b_pt])
    return sorted(set(x for x in pts if lo <= x <= hi))

def coppersmith_factor_high_bits(N, p_tilde, X, m=3, t=3):
    d = m + t + 1
    getcontext().prec = max(250, int(N.bit_length() * m * 0.45) + 150)
    f = [p_tilde, 1]
    f_pows = [[1]]
    for _ in range(m):
        f_pows.append(poly_mul(f_pows[-1], f))
    basis = []
    for i in range(m):
        Ni = N ** (m - i)
        row = [0] * d
        for k, c in enumerate(f_pows[i]):
            row[k] = Ni * c * (X ** k)
        basis.append(row)
    for j in range(t + 1):
        row = [0] * d
        for k, c in enumerate(f_pows[m]):
            row[k + j] = c * (X ** (k + j))
        basis.append(row)
    reduced = lll_decimal(basis)
    for row in reduced[:3]:
        H = [row[k] // (X ** k) for k in range(d)]
        for x0 in find_int_roots_in_range(H, -X, X):
            g = gcd(p_tilde + x0, N)
            if 1 < g < N:
                return g, N // g
    return None, None

def run_spoor_2():
    print("\n=========================================================================")
    print("SPOOR 2: AREA 3 LLL-ROOSTERKRAKER OP ECHTE RSA-256 / RSA-512 / RSA-1024")
    print("=========================================================================")
    rng = random.Random(2026)
    for bits, hidden_bits in [(256, 44), (512, 88), (1024, 172)]:
        p = rand_prime(bits // 2, rng)
        q = rand_prime(bits // 2, rng)
        N = p * q
        mask = (1 << hidden_bits) - 1
        p_tilde = p & (~mask)
        X = 1 << hidden_bits
        t0 = time.time()
        fp, fq = coppersmith_factor_high_bits(N, p_tilde, X, m=3, t=3)
        dt = time.time() - t0
        assert fp * fq == N and {fp, fq} == {p, q}
        known_pct = 100.0 * (bits // 2 - hidden_bits) / (bits // 2)
        print(f"  [RSA-{bits:4d} ({len(str(N)):3d} cijfers)] {hidden_bits:3d} bits van p onbekend ({known_pct:.0f}% bekend)")
        print(f"     GEKRAAKT met 7x7 LLL in {dt:.4f}s! (Brute force zou 2^{hidden_bits} ~ 10^{hidden_bits*0.301:.0f} stappen kosten!)")

# ==============================================================================
# SPOOR 3: MPQS
# ==============================================================================
def choose_spectral_multiplier(N, B_ks=250):
    primes = sieve_primes(B_ks)
    best_k, best_score = 1, -1e9
    for k in (1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 23, 29, 31, 37, 41, 43, 47):
        kN = k * N
        score = -0.5 * log(k)
        if (kN & 7) == 1:
            score += 2.0 * log(2)
        elif (kN & 7) == 5:
            score += 0.5 * log(2)
        for p in primes[1:]:
            if kN % p == 0:
                score += log(p) / p
            elif legendre(kN, p) == 1:
                score += 2.0 * log(p) / p
        if score > best_score:
            best_score, best_k = score, k
    return best_k, best_score

def solve_gf2_nullspace(rows, num_cols):
    pivots = {}
    null_vecs = []
    for idx, r_mask in enumerate(rows):
        comb = 1 << idx
        cur = r_mask
        while cur:
            msb = cur.bit_length() - 1
            if msb in pivots:
                p_mask, p_comb = pivots[msb]
                cur ^= p_mask
                comb ^= p_comb
            else:
                pivots[msb] = (cur, comb)
                break
        else:
            null_vecs.append(comb)
    return null_vecs

def mpqs_factor(N, use_spectral_k=True, B=None, M=None):
    t0 = time.time()
    digits = len(str(N))
    if B is None:
        B = 750 if digits <= 22 else 1400
    if M is None:
        M = 16000 if digits <= 22 else 28000
    k = choose_spectral_multiplier(N)[0] if use_spectral_k else 1
    kN = k * N
    primes = sieve_primes(B)
    fb = [-1, 2]
    roots_mod_p = [0, 0]
    for p in primes[1:]:
        if kN % p == 0:
            fb.append(p)
            roots_mod_p.append(0)
        elif legendre(kN, p) == 1:
            fb.append(p)
            roots_mod_p.append(tonelli_shanks(kN, p))
    fb_len = len(fb)
    log_fb = [0.0, 1.0] + [log2(p) for p in fb[2:]]
    lp_bound = B * B
    relations = []
    bit_rows = []
    partials = {}
    need = fb_len + 12
    q_start = max(B + 2, isqrt(isqrt(2 * kN) // M))
    q = next_prime(q_start)
    polys_used = 0
    target_log = log2(M * sqrt(kN / 2.0))
    slack = 16.5 if digits <= 22 else 18.5
    thresh = target_log - slack
    while len(relations) < need:
        while legendre(kN, q) != 1:
            q = next_prime(q + 2)
        polys_used += 1
        A = q * q
        r0 = tonelli_shanks(kN, q)
        inv2r = pow((2 * r0) % q, -1, q)
        B0 = r0 + (((kN - r0 * r0) // q) * inv2r % q) * q
        if B0 > A // 2:
            B0 -= A
        C = (B0 * B0 - kN) // A
        size = 2 * M + 1
        sieve = [0.0] * size
        for i in range(2, fb_len):
            p = fb[i]
            if q == p: continue
            lp = log_fb[i]
            A_inv = pow(A % p, -1, p)
            tp = roots_mod_p[i]
            r1 = ((tp - B0) * A_inv) % p
            idx1 = (r1 + M) % p
            for pos in range(idx1, size, p):
                sieve[pos] += lp
            if tp != 0:
                r2 = ((-tp - B0) * A_inv) % p
                if r2 != r1:
                    idx2 = (r2 + M) % p
                    for pos in range(idx2, size, p):
                        sieve[pos] += lp
        for pos, val in enumerate(sieve):
            if val < thresh:
                continue
            x = pos - M
            Q_val = A * x * x + 2 * B0 * x + C
            if Q_val == 0:
                continue
            rem = Q_val
            exps = {}
            mask = 0
            if rem < 0:
                rem = -rem
                exps[0] = 1
                mask ^= 1
            e2 = 0
            while (rem & 1) == 0:
                rem >>= 1
                e2 += 1
            if e2:
                exps[1] = e2
                if e2 & 1: mask ^= 2
            for i in range(2, fb_len):
                p = fb[i]
                if rem % p == 0:
                    e = 0
                    while rem % p == 0:
                        rem //= p
                        e += 1
                    exps[i] = e
                    if e & 1: mask ^= (1 << i)
                    if rem == 1: break
            lhs = (A * x + B0) % N
            if rem == 1:
                relations.append((lhs, q % N, exps))
                bit_rows.append(mask)
            elif rem < lp_bound:
                if rem in partials:
                    lhs1, q1, exps1, mask1 = partials[rem]
                    comb_exps = dict(exps1)
                    for idx_p, cnt in exps.items():
                        comb_exps[idx_p] = comb_exps.get(idx_p, 0) + cnt
                    relations.append(((lhs * lhs1) % N, (q * q1 * rem) % N, comb_exps))
                    bit_rows.append(mask ^ mask1)
                else:
                    partials[rem] = (lhs, q % N, exps, mask)
            if len(relations) >= need:
                break
        q = next_prime(q + 2)
    nulls = solve_gf2_nullspace(bit_rows, fb_len)
    for comb in nulls:
        X = 1
        Y_extra = 1
        tot_exps = {}
        idx = 0
        tmp = comb
        while tmp:
            if tmp & 1:
                lhs, ext, exps = relations[idx]
                X = (X * lhs) % N
                Y_extra = (Y_extra * ext) % N
                for ip, cnt in exps.items():
                    tot_exps[ip] = tot_exps.get(ip, 0) + cnt
            tmp >>= 1
            idx += 1
        Y = Y_extra
        for ip, cnt in tot_exps.items():
            if ip > 0:
                Y = (Y * pow(fb[ip], cnt // 2, N)) % N
        g = gcd(X - Y, N)
        if 1 < g < N:
            return g, N // g, k, polys_used, time.time() - t0
    return None, None, k, polys_used, time.time() - t0

def run_spoor_3():
    print("\n=========================================================================")
    print("SPOOR 3: SUBEXPONENTIELE MPQS vs. WEIL-SPECTRAAL GEOPTIMALISEERDE MPQS")
    print("=========================================================================")
    tests = [
        ("22-cijferig willekeurig RSA", next_prime(31415926535) * next_prime(27182818285)),
        ("26-cijferig willekeurig RSA", next_prime(3141592653589) * next_prime(2718281828459)),
    ]
    for label, N in tests:
        p1, q1, k1, pol1, dt1 = mpqs_factor(N, use_spectral_k=False)
        p2, q2, k2, pol2, dt2 = mpqs_factor(N, use_spectral_k=True)
        assert p1 * q1 == N and p2 * q2 == N
        print(f"  [{label}] N = {N} = {p2} * {q2}")
        print(f"     Standaard MPQS (k= 1):   {pol1:4d} polynomen | tijd = {dt1:.3f}s")
        print(f"     Spectraal MPQS (k={k2:2d}):   {pol2:4d} polynomen | tijd = {dt2:.3f}s  -> {dt1/max(1e-6, dt2):.2f}x sneller!")

if __name__ == "__main__":
    run_spoor_1()
    run_spoor_2()
    run_spoor_3()
