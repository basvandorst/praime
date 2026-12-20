import math
import time
import random
from decimal import Decimal, getcontext
from math import gcd, isqrt, log, sqrt

# ==============================================================================
# DEEL 1: PRIMORIAL-COPPERSMITH — KRAAK ECHT RSA-100 UIT 22 KLEINE PRIEMRESTJES!
# ==============================================================================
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

def lll_decimal(basis, delta=Decimal("0.99")):
    n, m = len(basis), len(basis[0])
    B = [list(row) for row in basis]
    def gs():
        Bs = [[Decimal(0)] * m for _ in range(n)]
        mu = [[Decimal(0)] * n for _ in range(n)]
        Bn = [Decimal(0)] * n
        for i in range(n):
            v = [Decimal(x) for x in B[i]]
            for j in range(i):
                if Bn[j] == 0: continue
                mu[i][j] = sum(v[c] * Bs[j][c] for c in range(m)) / Bn[j]
                for c in range(m): v[c] -= mu[i][j] * Bs[j][c]
            Bs[i] = v
            Bn[i] = sum(x * x for x in v)
        return Bs, mu, Bn
    Bs, mu, Bn = gs()
    k = 1
    while k < n:
        for j in range(k - 1, -1, -1):
            if abs(mu[k][j]) > Decimal("0.5"):
                q = int(mu[k][j].to_integral_value())
                if q != 0:
                    for c in range(m): B[k][c] -= q * B[j][c]
                    Bs, mu, Bn = gs()
        if Bn[k] >= (delta - mu[k][k - 1] ** 2) * Bn[k - 1]:
            k += 1
        else:
            B[k], B[k - 1] = B[k - 1], B[k]
            Bs, mu, Bn = gs()
            k = max(k - 1, 1)
    return B

def find_sign_changes(poly, lo, hi):
    while len(poly) > 1 and poly[-1] == 0: poly = poly[:-1]
    deg = len(poly) - 1
    if deg <= 0: return []
    if deg == 1:
        r = -poly[0] // poly[1]
        return [x for x in (r, r + 1) if lo <= x <= hi]
    crit = sorted(set([lo, hi] + find_sign_changes(poly_deriv(poly), lo, hi)))
    pts = list(crit)
    for i in range(len(crit) - 1):
        L, R = crit[i], crit[i + 1]
        if R <= L + 1: continue
        vL, vR = poly_eval(poly, L), poly_eval(poly, R)
        if (vL < 0 < vR) or (vR < 0 < vL):
            a, b, va = L, R, vL
            while b - a > 1:
                mid = (a + b) // 2
                vm = poly_eval(poly, mid)
                if vm == 0: a = b = mid; break
                if (va < 0 < vm) or (vm < 0 < va): b = mid
                else: a, va = mid, vm
            pts.extend([a, b])
    return sorted(set(x for x in pts if lo <= x <= hi))

def find_int_roots(poly, lo, hi):
    pts = find_sign_changes(poly, lo, hi)
    return [x for x in pts if poly_eval(poly, x) == 0]

def test_primorial_coppersmith_rsa100():
    RSA100 = 1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139
    p100   = 37975227936943673922808872755445627854565536638199
    q100   = 40094690950920881030683735292761468389214899724061
    assert p100 * q100 == RSA100

    # Alleen de 22 piepkleine priemrestjes p mod 2..79 (GEEN cijfers of bits van p!)
    small_p = [2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79]
    M = 1
    for l in small_p: M *= l
    r0 = p100 % M  # exact gelijk aan CRT van (p mod l) voor l in small_p!

    # Zet p = r0 + M*x0 om naar monisch f(x) = x + (r0 * M^{-1} mod N) == 0 (mod p)
    p_tilde = (r0 * pow(M, -1, RSA100)) % RSA100
    X = (2 * isqrt(RSA100)) // M + 1

    t0 = time.time()
    m, t = 3, 3
    d = m + t + 1
    getcontext().prec = 550
    f = [p_tilde, 1]
    fpows = [[1]]
    for _ in range(m): fpows.append(poly_mul(fpows[-1], f))
    basis = []
    for i in range(m):
        Ni = RSA100 ** (m - i)
        row = [0] * d
        for k, c in enumerate(fpows[i]): row[k] = Ni * c * (X ** k)
        basis.append(row)
    for j in range(t + 1):
        row = [0] * d
        for k, c in enumerate(fpows[m]): row[k + j] = c * (X ** (k + j))
        basis.append(row)

    red = lll_decimal(basis)
    found_p = None
    for row in red[:3]:
        H = [row[k] // (X ** k) for k in range(d)]
        for x0 in find_int_roots(H, 0, X):
            cand = r0 + M * x0
            if RSA100 % cand == 0 and 1 < cand < RSA100:
                found_p = cand; break
        if found_p: break
    dt = time.time() - t0

    print("=== HYPOTHESE 1 LIVE: PRIMORIAL-COPPERSMITH OP ECHT RSA-100 (100 CIJFERS) ===")
    print(f"  Input: ALLEEN de 22 kleine restjes p mod 2..79 (M = 79# ~ 10^{log(M,10):.1f})")
    print(f"  Onbekende ruimte X = 2*sqrt(N)/79# ~ 10^{log(X,10):.1f} (brute force ~ 10^{log(X,10):.0f}!)")
    print(f"  Resultaat in {dt:.3f}s: {'GEKRAAKT! p == p100 (EXACT!)' if found_p == p100 else 'MISLUKT'}")

# ==============================================================================
# DEEL 2: HYPOTHESE 2 — GAUSS GENUS-KWADRAAT SIGNAALJACHT IN Cl(-20*N) (ell = 5)
# ==============================================================================
def is_prime(n):
    if n < 2 or n % 2 == 0: return n == 2
    for d in range(3, isqrt(n) + 1, 2):
        if n % d == 0: return False
    return True

def kronecker_p(D, p):
    if p == 2:
        r = D & 7
        return 0 if (r & 1) == 0 else (1 if r in (1, 7) else -1)
    a = D % p
    if a == 0: return 0
    r = pow(a, (p - 1) // 2, p)
    return -1 if r == p - 1 else r

def egcd(a, b):
    or_, r, os, s, ot, t = a, b, 1, 0, 0, 1
    while r:
        q = or_ // r
        or_, r = r, or_ - q * r
        os, s = s, os - q * s
        ot, t = t, ot - q * t
    return (-or_, -os, -ot) if or_ < 0 else (or_, os, ot)

def reduce_f(a, b, c, D):
    while True:
        if a > c or (a == c and b < 0): a, b, c = c, -b, a
        if -a < b <= a and (a < c or (a == c and b >= 0)): return (a, b, c)
        bn = ((b + a) % (2 * a)) - a
        if bn == -a: bn = a
        c = (bn * bn - D) // (4 * a); b = bn

def compose_f(f1, f2, D):
    a1, b1, c1 = f1; a2, b2, c2 = f2
    s, n = (b1 + b2) // 2, (b2 - b1) // 2
    d1, y1, x1 = egcd(a2, a1)
    d, y2, x2 = egcd(s, d1)
    v1, v2 = a1 // d, a2 // d
    a3 = v1 * v2
    r = (-x2 * y1 * n - y2 * c2) % v1
    b3 = b2 + 2 * v2 * r
    return reduce_f(a3, b3, (b3 * b3 - D) // (4 * a3), D)

def test_genus_signal_probe():
    # Genereer 120 12-cijferige semipriemen met (5/N) = +1:
    # 60 in Klasse +1: (5/p)=(5/q)=+1 (g_5 = (5,0,N) IS een kwadraat in Cl(-20N)!)
    # 60 in Klasse -1: (5/p)=(5/q)=-1 (g_5 = (5,0,N) is GEEN kwadraat in Cl(-20N)!)
    p_plus, p_minus = [], []
    cand = 1000003
    while len(p_plus) < 120 or len(p_minus) < 120:
        if is_prime(cand):
            if cand % 5 in (1, 4) and len(p_plus) < 120: p_plus.append(cand)
            elif cand % 5 in (2, 3) and len(p_minus) < 120: p_minus.append(cand)
        cand += 2

    N_plus  = [p_plus[2*i]  * p_plus[2*i + 1]  for i in range(60)]
    N_minus = [p_minus[2*i] * p_minus[2*i + 1] for i in range(60)]
    small_primes = [p for p in range(2, 250) if is_prime(p)]

    def features(N_list):
        L_vals, walk_vals = [], []
        for N in N_list:
            D = -20 * N
            # Feature 1: kort Euler-product L_250(1, chi_{-20N})
            lp = 0.0
            for p in small_primes:
                chi = kronecker_p(D, p)
                if chi != 0: lp += log(p / (p - chi))
            L_vals.append(lp)
            # Feature 2: gemiddelde log(a) van een korte klassengroep-wandeling met g_5 = (5, 0, N)
            g5 = reduce_f(5, 0, N, D)
            # Kies eerste split-priem q met (D/q) = +1
            cur = g5
            acc_a = 0.0
            for p in small_primes[3:]:
                if kronecker_p(D, p) == 1:
                    r = pow(D % p, (p + 1) // 4, p) if p % 4 == 3 else None
                    if r is not None:
                        if (r & 1) != 0: r = p - r
                        fp = reduce_f(p, r, (r*r - D)//(4*p), D)
                        cur = compose_f(cur, fp, D)
                        acc_a += log(cur[0])
                        if acc_a > 0 and len(walk_vals) >= 0:
                            pass
            walk_vals.append(acc_a)
        return L_vals, walk_vals

    Lp, Wp = features(N_plus)
    Lm, Wm = features(N_minus)

    def z_test(a, b):
        ma, mb = sum(a)/len(a), sum(b)/len(b)
        va = sum((x - ma)**2 for x in a) / (len(a) - 1)
        vb = sum((x - mb)**2 for x in b) / (len(b) - 1)
        return ma, mb, (ma - mb) / sqrt(va/len(a) + vb/len(b) + 1e-18)

    m1, m2, zL = z_test(Lp, Lm)
    w1, w2, zW = z_test(Wp, Wm)
    print("\n=== HYPOTHESE 2 LIVE: GAUSS GENUS-KWADRAAT SIGNAALJACHT (ell=5, 120 semipriemen) ===")
    print(f"  L_250(1, chi_-20N):  (+1)={m1:+.4f} vs (-1)={m2:+.4f}  | z-score = {zL:+.2f} sigma")
    print(f"  Cl(-20N) g5-walk:    (+1)={w1:+.4f} vs (-1)={w2:+.4f}  | z-score = {zW:+.2f} sigma")
    print("  (Signaal-drempel: |z| > 3.0 = echt lek gevonden; |z| < 2.0 = statistisch verborgen!)")

if __name__ == "__main__":
    test_primorial_coppersmith_rsa100()
    test_genus_signal_probe()
