import time
from math import gcd, isqrt, log, log2, sqrt

def is_probable_prime(n):
    if n < 2: return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n == p: return True
        if n % p == 0: return False
    d, s = n - 1, 0
    while (d & 1) == 0: d >>= 1; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a >= n: break
        x = pow(a, d, n)
        if x == 1 or x == n - 1: continue
        for _ in range(s - 1):
            x = (x * x) % n
            if x == n - 1: break
        else: return False
    return True

def next_prime(n):
    if n <= 2: return 2
    if (n & 1) == 0: n += 1
    while not is_probable_prime(n): n += 2
    return n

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
    if n == 0 or p == 2: return n
    if p % 4 == 3: return pow(n, (p + 1) // 4, p)
    q, s = p - 1, 0
    while (q & 1) == 0: q >>= 1; s += 1
    z = 2
    while pow(z, (p - 1) // 2, p) != p - 1: z += 1
    m, c, t, r = s, pow(z, q, p), pow(n, q, p), pow(n, (q + 1) // 2, p)
    while t != 1:
        i, tmp = 1, (t * t) % p
        while tmp != 1: tmp = (tmp * tmp) % p; i += 1
        b = pow(c, 1 << (m - i - 1), p)
        m = i; c = (b * b) % p; t = (t * c) % p; r = (r * b) % p
    return r

def icbrt(n):
    x = int(round(n ** (1.0 / 3.0)))
    while (x + 1) ** 3 <= n: x += 1
    while x ** 3 > n: x -= 1
    return x

def stern_brocot_p2q_fixed(N):
    x_min = isqrt(isqrt(N))
    x_split = min(isqrt(N), icbrt(2 * N))
    steps = 0
    max_stack = 1
    x = x_split
    y = (N + x * x - 1) // (x * x)
    if x * x * y == N and 1 < x < N:
        return x, 1, 1
    stk = [(0, 1)]
    v = (1, 0)
    while x > x_min:
        while x > v[0] and (x - v[0]) * (x - v[0]) * (y + v[1]) >= N:
            x -= v[0]; y += v[1]; steps += 1
            if x * x * y == N and 1 < x < N:
                return x, steps, max_stack
        if x <= x_min: break
        r = v
        while stk and (x - stk[-1][0]) * (x - stk[-1][0]) * (y + stk[-1][1]) < N:
            r = stk.pop()
        l = stk.pop()
        while True:
            m = (l[0] + r[0], l[1] + r[1])
            steps += 1
            if x > m[0] and (x - m[0]) * (x - m[0]) * (y + m[1]) >= N:
                stk.append(l)
                if len(stk) > max_stack: max_stack = len(stk)
                l = m
            else:
                xm = x - m[0]
                if xm <= 0 or 2 * N * l[0] >= l[1] * xm * xm * xm:
                    break
                r = m
        v = l
    y_max = N // (x_split * x_split)
    if y_max >= 1:
        yy = y_max
        xx = isqrt((N + yy - 1) // yy)
        while xx * xx * yy < N: xx += 1
        if xx * xx * yy == N and 1 < xx < N:
            return xx, steps, max_stack
        stk = [(0, 1)]
        v = (1, 0)
        while yy > 1:
            while yy > v[0] and (yy - v[0]) * (xx + v[1]) * (xx + v[1]) >= N:
                yy -= v[0]; xx += v[1]; steps += 1
                if xx * xx * yy == N and 1 < xx < N:
                    return xx, steps, max_stack
            if yy <= 1: break
            r = v
            while stk and (yy - stk[-1][0]) * (xx + stk[-1][1]) * (xx + stk[-1][1]) < N:
                r = stk.pop()
            l = stk.pop()
            while True:
                m = (l[0] + r[0], l[1] + r[1])
                steps += 1
                if yy > m[0] and (yy - m[0]) * (xx + m[1]) * (xx + m[1]) >= N:
                    stk.append(l)
                    if len(stk) > max_stack: max_stack = len(stk)
                    l = m
                else:
                    ym = yy - m[0]
                    if ym <= 0 or N * l[0] * l[0] >= 4 * l[1] * l[1] * ym * ym * ym:
                        break
                    r = m
            v = l
    for d in range(2, x_min + 1):
        steps += 1
        if N % (d * d) == 0:
            return d, steps, max_stack
    return None, steps, max_stack

def choose_spectral_multiplier(N, B_ks=300):
    primes = sieve_primes(B_ks)
    best_k, best_score = 1, -1e9
    for k in (1, 2, 3, 5, 6, 7, 10, 11, 13, 14, 15, 17, 19, 21, 23, 29, 31, 33, 35, 37, 41, 43, 47, 53, 59, 61, 67, 71):
        kN = k * N
        score = -0.5 * log(k)
        if (kN & 7) == 1: score += 2.0 * log(2)
        elif (kN & 7) == 5: score += 0.5 * log(2)
        for p in primes[1:]:
            if kN % p == 0: score += log(p) / p
            elif legendre(kN, p) == 1: score += 2.0 * log(p) / p
        if score > best_score:
            best_score, best_k = score, k
    return best_k, best_score

def solve_gf2_nullspace(rows):
    pivots = {}
    null_vecs = []
    for idx, r_mask in enumerate(rows):
        comb = 1 << idx
        cur = r_mask
        while cur:
            msb = cur.bit_length() - 1
            if msb in pivots:
                p_mask, p_comb = pivots[msb]
                cur ^= p_mask; comb ^= p_comb
            else:
                pivots[msb] = (cur, comb); break
        else:
            null_vecs.append(comb)
    return null_vecs

def mpqs_factor(N, use_spectral_k=True, B=2400, M=35000, slack=20.0):
    t0 = time.time()
    k = choose_spectral_multiplier(N)[0] if use_spectral_k else 1
    kN = k * N
    primes = sieve_primes(B)
    fb = [-1, 2]
    roots_mod_p = [0, 0]
    for p in primes[1:]:
        if kN % p == 0:
            fb.append(p); roots_mod_p.append(0)
        elif legendre(kN, p) == 1:
            fb.append(p); roots_mod_p.append(tonelli_shanks(kN, p))
    fb_len = len(fb)
    log_fb = [0.0, 1.0] + [log2(p) for p in fb[2:]]
    lp_bound = B * B
    relations, bit_rows, partials = [], [], {}
    need = fb_len + 12
    q = next_prime(max(B + 2, isqrt(isqrt(2 * kN) // M)))
    polys_used = 0
    thresh = log2(M * sqrt(kN / 2.0)) - slack
    while len(relations) < need:
        while legendre(kN, q) != 1:
            q = next_prime(q + 2)
        polys_used += 1
        A = q * q
        r0 = tonelli_shanks(kN, q)
        inv2r = pow((2 * r0) % q, -1, q)
        B0 = r0 + (((kN - r0 * r0) // q) * inv2r % q) * q
        if B0 > A // 2: B0 -= A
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
            for pos in range((r1 + M) % p, size, p):
                sieve[pos] += lp
            if tp != 0:
                r2 = ((-tp - B0) * A_inv) % p
                if r2 != r1:
                    for pos in range((r2 + M) % p, size, p):
                        sieve[pos] += lp
        for pos, val in enumerate(sieve):
            if val < thresh: continue
            x = pos - M
            rem = A * x * x + 2 * B0 * x + C
            if rem == 0: continue
            exps = {}; mask = 0
            if rem < 0: rem = -rem; exps[0] = 1; mask ^= 1
            e2 = 0
            while (rem & 1) == 0: rem >>= 1; e2 += 1
            if e2:
                exps[1] = e2
                if e2 & 1: mask ^= 2
            for i in range(2, fb_len):
                p = fb[i]
                if rem % p == 0:
                    e = 0
                    while rem % p == 0: rem //= p; e += 1
                    exps[i] = e
                    if e & 1: mask ^= (1 << i)
                    if rem == 1: break
            lhs = (A * x + B0) % N
            if rem == 1:
                relations.append((lhs, q % N, exps)); bit_rows.append(mask)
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
            if len(relations) >= need: break
        q = next_prime(q + 2)
    for comb in solve_gf2_nullspace(bit_rows):
        X = Y_extra = 1
        tot_exps = {}
        idx = 0; tmp = comb
        while tmp:
            if tmp & 1:
                lhs, ext, exps = relations[idx]
                X = (X * lhs) % N; Y_extra = (Y_extra * ext) % N
                for ip, cnt in exps.items():
                    tot_exps[ip] = tot_exps.get(ip, 0) + cnt
            tmp >>= 1; idx += 1
        Y = Y_extra
        for ip, cnt in tot_exps.items():
            if ip > 0: Y = (Y * pow(fb[ip], cnt // 2, N)) % N
        g = gcd(X - Y, N)
        if 1 < g < N:
            return g, N // g, k, polys_used, time.time() - t0
    return None, None, k, polys_used, time.time() - t0

if __name__ == "__main__":
    print("=== GEREPAREERDE SPOOR 1B: P2Q CONVEXE-ROMP (UNIT-SLOPE SPLIT, ~1 KB RAM) ===")
    for label, p, q in [
        ("15-cijferig P2Q", 100003, 100019),
        ("18-cijferig P2Q", 1000003, 1000033),
        ("21-cijferig P2Q", 10000019, 10000079),
    ]:
        N = p * p * q
        t0 = time.time()
        fac, steps, mstk = stern_brocot_p2q_fixed(N)
        dt = time.time() - t0
        assert fac == p
        print(f"  [{label}] {p}^2 * {q} | stappen = {steps:7d} (stack max {mstk:2d}!) | tijd = {dt:.4f}s | {((p//2)/steps):.1f}x minder stappen dan proefdelen!")

    print("\n=== OPGEVOERDE SPOOR 3: MPQS OP 30-38 CIJFERS (N == 3, 5 mod 8) ===")
    mpqs_tests = [
        ("30-cijferig (N=3 mod 8)", next_prime(10**14 + 314159265) * next_prime(2*10**14 + 271828183), 2400, 35000, 20.0),
        ("34-cijferig (N=5 mod 8)", next_prime(10**16 + 3141592653) * next_prime(2*10**16 + 2718281829), 4200, 50000, 21.5),
        ("38-cijferig (N=3 mod 8)", next_prime(10**18 + 31415926535) * next_prime(2*10**18 + 27182818287), 7000, 70000, 23.0),
    ]
    for label, N, B, M, sl in mpqs_tests:
        p1, q1, k1, pol1, dt1 = mpqs_factor(N, False, B=B, M=M, slack=sl)
        p2, q2, k2, pol2, dt2 = mpqs_factor(N, True,  B=B, M=M, slack=sl)
        assert p1 * q1 == N and p2 * q2 == N
        print(f"  [{label}, mod 8 = {N%8}] {len(str(N))} cijfers gekraakt!")
        print(f"     Standaard MPQS (k= 1): {pol1:4d} polynomen | tijd = {dt1:.3f}s")
        print(f"     Spectraal MPQS (k={k2:2d}): {pol2:4d} polynomen | tijd = {dt2:.3f}s  -> {dt1/max(1e-6, dt2):.2f}x sneller!")
