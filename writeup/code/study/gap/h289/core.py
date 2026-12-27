"""h289 core: P1 (architecture), P3 (h odd), P4 (parity of the full-period sum).

Exact integers / Fractions throughout. No float anywhere.
"""
import json, math
from fractions import Fraction as Fr
from sympy import isprime, legendre_symbol


def hclass(q):
    """h(-q) by counting reduced binary quadratic forms b^2-4ac = -q, b^2-4ac<0.

    Reduced: |b| <= a <= c, and b >= 0 when |b| == a or a == c.
    Independent of any class-number library and of the floor-sum algebra.
    """
    D = -q
    cnt = 0
    b = D % 2                     # b = D mod 2 parity is forced
    while b * b <= q / 3.0 + 1:
        m4 = b * b - D
        if m4 % 4 == 0:
            m = m4 // 4           # = a*c > 0
            a = max(b, 1)
            while a * a <= m:
                if m % a == 0:
                    c = m // a
                    if b <= a <= c:
                        if b == 0 or b == a or a == c:
                            cnt += 1
                        else:
                            cnt += 2
                a += 1
        b += 2
    return cnt


def Shalf(Y):
    s = math.isqrt(Y)
    return sum(Y // a for a in range(1, s + 1)), s


def D_brute(Y):
    return sum(Y // n for n in range(1, Y + 1))


def S_full(a, q):
    return sum((a * t * t) // q for t in range(q))


out = {}

# ---- P1: D(Y) = 2*D_half - floor(sqrt Y)^2, and parity by XOR of block sums -----------
f1 = n1 = 0
for Y in list(range(2, 400)) + [1000, 5000, 10000, 20011, 50000]:
    dh, s = Shalf(Y)
    if D_brute(Y) != 2 * dh - s * s:
        f1 += 1
    n1 += 1

f1b = n1b = 0
for Y in (10**6 + 7, 10**7 + 19, 123456791, 10**8 + 7):
    dh, s = Shalf(Y)
    x = 0
    a = 1
    while a <= s:                       # blocks of 38; each block sum is an integer
        b = min(s, a + 37)
        x ^= (sum(Y // t for t in range(a, b + 1)) & 1)
        a = b + 1
    if x != (dh & 1):
        f1b += 1
    n1b += 1
out["P1"] = {"identity_failures": f1, "identity_n": n1,
             "xor_failures": f1b, "xor_n": n1b}

# ---- P3: h(-q) odd for every prime q = 3 mod 4 ---------------------------------------
primes34 = [q for q in range(7, 2001) if q % 4 == 3 and isprime(q)]
hs = {q: hclass(q) for q in primes34}
even = [q for q in primes34 if hs[q] % 2 == 0]
out["P3"] = {"n_primes": len(primes34), "n_even_h": len(even), "even_h": even[:20],
             "sample": {q: hs[q] for q in (7, 11, 19, 1091, 1999) if q in hs},
             "max_h": max(hs.values())}

# ---- P4: full-period parity from elementary terms, for every a -----------------------
def pred_parity(a, q):
    E1 = Fr(a * (q - 1) * (2 * q - 1), 6)
    E2 = Fr(q - 1, 2)
    assert E1.denominator == 1 and E2.denominator == 1, (a, q)
    return (1 + int(E1) + int(E2)) % 2


fail_prop7, fail_par = [], []
n4 = 0
test_q = [q for q in primes34 if q <= 700]
for q in test_q:
    h = hs[q]
    for a in range(1, min(q, 13)):
        if math.gcd(a, q) != 1:
            continue
        S = S_full(a, q)
        n4 += 1
        chi = legendre_symbol(a, q)
        lhs = chi * (S - Fr(a * (q - 1) * (2 * q - 1), 6) + Fr(q - 1, 2))
        if lhs != h:
            fail_prop7.append((q, a, str(lhs), h))
        if S % 2 != pred_parity(a, q):
            fail_par.append((q, a, S % 2, pred_parity(a, q)))
out["P4"] = {"n_tests": n4, "n_primes": len(test_q),
             "prop7_failures": len(fail_prop7), "prop7_sample": fail_prop7[:8],
             "parity_failures": len(fail_par), "parity_sample": fail_par[:8]}

print(json.dumps(out, indent=1, default=str))
json.dump(out, open("core.json", "w"), indent=1, default=str)
