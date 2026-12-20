import math
import time
from math import gcd, isqrt, log2

def sieve_primes(limit):
    s = bytearray(b"\x01") * (limit + 1)
    s[0:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if s[p]:
            s[p*p : limit + 1 : p] = b"\x00" * ((limit - p*p) // p + 1)
    return [i for i, v in enumerate(s) if v]

def icbrt(n):
    x = int(round(n ** (1.0 / 3.0)))
    while (x + 1) ** 3 <= n: x += 1
    while x ** 3 > n: x -= 1
    return x

def legendre(a, p):
    a %= p
    if a == 0: return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r

# ==============================================================================
# 1. ALGEBRA IN DE RING Z[alpha] / (f(alpha)) (MONISCH GRAAD 3)
# ==============================================================================
def poly_eval(f, x):
    acc = 0
    for c in reversed(f):
        acc = acc * x + c
    return acc

def poly_deriv(f):
    return [i * f[i] for i in range(1, len(f))]

def poly_mul_mod(A, B, f, mod=None):
    """Vermenigvuldigt A(alpha)*B(alpha) mod f(alpha) (exact over Z als mod=None)."""
    res = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                res[i + j] += a * b
    # Reduceer modulo monisch graad-3 f = [c0, c1, c2, 1]
    for k in range(len(res) - 1, 2, -1):
        lead = res[k]
        if lead:
            res[k - 3]     -= lead * f[0]
            res[k - 2]     -= lead * f[1]
            res[k - 1]     -= lead * f[2]
            res[k] = 0
    out = res[:3]
    if mod is not None:
        out = [x % mod for x in out]
    return out

def poly_pow_mod(A, e, f, mod):
    res = [1, 0, 0]
    base = [x % mod for x in A]
    while e > 0:
        if e & 1:
            res = poly_mul_mod(res, base, f, mod)
        base = poly_mul_mod(base, base, f, mod)
        e >>= 1
    return res

def hensel_sqrt_Z_alpha(gamma, f):
    """
    Trekt de EXACTE vierkantswortel beta(alpha) in Z[alpha] uit gamma(alpha)
    via F_{q^3} (q == 3 mod 4, f irreducibel mod q) + gekoppelde Newton-Hensel lift!
    """
    primes = sieve_primes(500)
    for q in primes:
        if q < 7 or (q & 3) != 3:
            continue
        # Graad-3 polynoom is irreducibel mod q <=> geen wortels in F_q!
        if any(poly_eval(f, x) % q == 0 for x in range(q)):
            continue
        g_mod = [c % q for c in gamma]
        if g_mod == [0, 0, 0]:
            continue

        # In F_{q^3} (met q^3 == 3 mod 4) is de wortel exact gamma^((q^3 + 1) / 4)!
        s = poly_pow_mod(g_mod, (q**3 + 1) // 4, f, q)
        if poly_mul_mod(s, s, f, q) != g_mod:
            return None  # Geen kwadraat in Z[alpha]!

        two_s = [(2 * c) % q for c in s]
        t = poly_pow_mod(two_s, q**3 - 2, f, q)  # t = (2*s)^{-1} mod (q, f)

        # Gekoppelde kwadratische Newton-Hensel lift (verdubbelt precisie elke stap!)
        M = q
        for _ in range(14):
            M2 = M * M
            s2 = poly_mul_mod(s, s, f, M2)
            diff = [(s2[i] - gamma[i]) % M2 for i in range(3)]
            corr = poly_mul_mod(diff, t, f, M2)
            s = [(s[i] - corr[i]) % M2 for i in range(3)]

            st = poly_mul_mod(s, t, f, M2)
            fac = [(-2 * st[i]) % M2 for i in range(3)]
            fac[0] = (fac[0] + 2) % M2
            t = poly_mul_mod(t, fac, f, M2)
            M = M2

            half = M // 2
            beta = [c - M if c > half else c for c in s]
            if poly_mul_mod(beta, beta, f, None) == gamma:
                return beta
        return None
    return None

# ==============================================================================
# 2. GF(2) GAUSS-ELIMINATIE VOOR NULRUIMTE
# ==============================================================================
def gf2_nullspace(rows):
    pivots = {}
    nulls = []
    for idx, mask in enumerate(rows):
        comb = 1 << idx
        cur = mask
        while cur:
            msb = cur.bit_length() - 1
            if msb in pivots:
                pm, pc = pivots[msb]
                cur ^= pm; comb ^= pc
            else:
                pivots[msb] = (cur, comb)
                break
        else:
            nulls.append(comb)
    return nulls

# ==============================================================================
# 3. COMPLETE GRAAD-3 GNFS ENGINE (Z[alpha] -> Z/NZ)
# ==============================================================================
def gnfs_degree3_factor(N, Br=320, Ba=450, A_max=4000, n_qcb=16):
    t0 = time.time()
    # Stap 1: Monisch graad-3 polynoom f(m) = N in grondtal m = floor(N^{1/3})
    m = icbrt(N)
    rem = N - m**3
    c2 = rem // (m * m); rem %= (m * m)
    c1 = rem // m
    c0 = rem % m
    f = [c0, c1, c2, 1]
    fp = poly_deriv(f)
    assert poly_eval(f, m) == N

    # Check toevallige rationale wortel van f (zou N direct splitsen!)
    primes_all = sieve_primes(max(Br, Ba) + 600)
    rfb = [p for p in primes_all if p <= Br]
    afb = []  # paren (p, r) met f(r) == 0 mod p en f'(r) != 0 mod p
    qcb = []  # Adleman kwadratische karakters (q, s) met q > Ba
    for p in primes_all:
        if p <= Ba:
            for r in range(p):
                if poly_eval(f, r) % p == 0 and poly_eval(fp, r) % p != 0:
                    afb.append((p, r))
        elif len(qcb) < n_qcb:
            for r in range(p):
                if poly_eval(f, r) % p == 0 and poly_eval(fp, r) % p != 0:
                    qcb.append((p, r))
                    if len(qcb) >= n_qcb:
                        break

    n_cols = 1 + len(rfb) + len(afb) + len(qcb)
    need = n_cols + 15
    log_rfb = [log2(p) for p in rfb]
    log_afb = [log2(p) for p, _ in afb]

    print(f"=== GRAAD-3 GNFS ALGEBRA: N = {N} ({len(str(N))} cijfers) ===")
    print(f"  f(x) = x^3 + {c2}*x^2 + {c1}*x + {c0}  met m = {m} (f(m) == N!)")
    print(f"  |RFB|={len(rfb)}, |AFB|={len(afb)}, |QCB|={len(qcb)} -> doel: {need} relaties")

    # Stap 2: Dubbele 1D-lijnzeef op a in [-A_max, A_max] voor b = 1, 2, ...
    relations = []  # (a, b, rat_exps_dict)
    bit_rows = []
    size = 2 * A_max + 1
    b = 0

    while len(relations) < need:
        b += 1
        s_rat = [0.0] * size
        s_alg = [0.0] * size

        # Rationele lijnzeef: a == b * m (mod p)
        for i, p in enumerate(rfb):
            lp = log_rfb[i]
            start = (b * m + A_max) % p
            for pos in range(start, size, p):
                s_rat[pos] += lp

        # Algebraische lijnzeef: a == b * r (mod p)
        for i, (p, r) in enumerate(afb):
            lp = log_afb[i]
            start = (b * r + A_max) % p
            for pos in range(start, size, p):
                s_alg[pos] += lp

        # Ruime drempels zodat gladde paren vlot binnenkomen
        tr_base = log2(max(2, A_max + b * m)) - 4.5
        ta_base = log2(max(2, abs(A_max**3 + c2*A_max**2*b + c1*A_max*b**2 + c0*b**3))) - 7.5

        for pos in range(size):
            if s_rat[pos] < tr_base or s_alg[pos] < ta_base:
                continue
            a = pos - A_max
            if a == 0 or gcd(abs(a), b) != 1:
                continue

            # Check rationele gladheid: r_val = a - b*m
            r_val = a - b * m
            if r_val == 0: continue
            mask = 0
            rat_exps = {}
            rem_r = r_val
            if rem_r < 0:
                rem_r = -rem_r
                mask ^= 1
            for i, p in enumerate(rfb):
                if rem_r % p == 0:
                    e = 0
                    while rem_r % p == 0:
                        rem_r //= p; e += 1
                    rat_exps[p] = e
                    if e & 1: mask ^= (1 << (1 + i))
                    if rem_r == 1: break
            if rem_r != 1:
                continue

            # Check algebraische norm-gladheid: F(a, b) = a^3 + c2*a^2*b + c1*a*b^2 + c0*b^3
            a_val = a**3 + c2 * a**2 * b + c1 * a * b**2 + c0 * b**3
            if a_val == 0: continue
            rem_a = abs(a_val)
            alg_ok = True
            col_off = 1 + len(rfb)
            for i, (p, r) in enumerate(afb):
                if (a - b * r) % p == 0:
                    if rem_a % p == 0:
                        e = 0
                        while rem_a % p == 0:
                            rem_a //= p; e += 1
                        if e & 1: mask ^= (1 << (col_off + i))
                        if rem_a == 1: break
            if rem_a != 1:
                continue

            # Adleman kwadratische karakters (dwingen echt kwadraat in Z[alpha] af!)
            q_off = col_off + len(afb)
            q_ok = True
            for j, (q, s_root) in enumerate(qcb):
                leg = legendre(a - b * s_root, q)
                if leg == 0:
                    q_ok = False; break
                if leg == -1:
                    mask ^= (1 << (q_off + j))
            if not q_ok:
                continue

            relations.append((a, b, rat_exps))
            bit_rows.append(mask)
            if len(relations) >= need:
                break

    print(f"  Verzameld: {len(relations)} dubbele relaties (tot b = {b}) in {time.time() - t0:.3f}s")

    # Stap 3: GF(2) nulruimte + exacte algebraische wortel beta(alpha) in Z[alpha]!
    fp_m = poly_eval(fp, m) % N
    fp2 = poly_mul_mod(fp, fp, f, None)

    for comb in gf2_nullspace(bit_rows):
        gamma = list(fp2)
        tot_rat = {}
        idx = 0; tmp = comb; cnt_rel = 0
        while tmp:
            if tmp & 1:
                a, b_val, rexps = relations[idx]
                gamma = poly_mul_mod(gamma, [a, -b_val, 0], f, None)
                for p, e in rexps.items():
                    tot_rat[p] = tot_rat.get(p, 0) + e
                cnt_rel += 1
            tmp >>= 1; idx += 1

        beta = hensel_sqrt_Z_alpha(gamma, f)
        if beta is None:
            continue

        # Ringhomomorfisme phi: alpha |-> m (mod N)!
        X = poly_eval(beta, m) % N
        Y_rat = 1
        for p, e in tot_rat.items():
            Y_rat = (Y_rat * pow(p, e // 2, N)) % N
        Y = (fp_m * Y_rat) % N

        g = gcd(X - Y, N)
        if 1 < g < N:
            dt = time.time() - t0
            print(f"  Exacte wortel beta(alpha) in Z[alpha] gevonden uit {cnt_rel} relaties!")
            print(f"  >>> GEKRAAKT VIA Z[alpha] -> Z/NZ IN {dt:.3f}s:  {min(g, N//g)} * {max(g, N//g)}! <<<\n")
            return min(g, N // g), max(g, N // g)
    return None, None

if __name__ == "__main__":
    for p, q in [
        (10007, 10009),        # 9 cijfers
        (100003, 100019),      # 11 cijfers
        (316237, 316259),      # 12 cijfers
    ]:
        N = p * q
        # Factorbasis moet meegroeien met N: met Br=320/Ba=450/A_max=4000 droogt de
        # zeef boven ~10 cijfers op (normen ~ b^3 worden nooit 450-glad).
        d = len(str(N))
        if d <= 9:   prm = dict(Br=320,  Ba=450,  A_max=4000)
        else:        prm = dict(Br=1200, Ba=1500, A_max=6000)
        fp, fq = gnfs_degree3_factor(N, **prm)
        assert fp * fq == N
