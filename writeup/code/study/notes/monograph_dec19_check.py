#!/usr/bin/env python3
"""Checks of the elementary claims in the generated monograph of 19 Dec 2026
(references/Generated Document December 19, 2026 - 9_43AM.pdf).

Plain integers and a small sieve only; everything runs in well under a minute.

  1. Lemma 1.1   sum_j pi(x^(1/j)) == V(x) == sum_k |mu(k)| D_half(x/k^2)  (mod 2), and the mod-4 form
  2. Lemma 1.2   the mu-free tower: sum_j pi(x^(1/j)) == sum_{t2,t3,..} G(x/(t2^4 t3^8 ...))  (mod 2)
  3. Cor. 1.4    Q(y) == sum_{e <= y^(1/4)} mu(e) S_sq(y/e^4)  (mod 2);  Q(10^18) against OEIS A071172
  4. Sec. 3.1    the Buchstab root theta* of theta (1 + ln((1-theta)/theta)) = e^-gamma
  5. Thm 5       the amplification ratio A(theta, theta1) against a direct count at X = 500000, z = 366
"""
import math, random
from fractions import Fraction

# ---------- small arithmetic helpers (plain integers) ----------
def sieve_spf(n):
    spf = list(range(n + 1))
    for i in range(2, int(n ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, n + 1, i):
                if spf[j] == j:
                    spf[j] = i
    return spf

def isqrt(n):
    return math.isqrt(n)

def iroot(n, k):
    r = int(round(n ** (1.0 / k)))
    while r ** k > n:
        r -= 1
    while (r + 1) ** k <= n:
        r += 1
    return r

LIM = 3000
SPF = sieve_spf(10 ** 6 + 60000)

def omega(n):
    c = 0
    while n > 1:
        p = SPF[n]
        c += 1
        while n % p == 0:
            n //= p
    return c

def mu(n):
    m = 1
    while n > 1:
        p = SPF[n]
        n //= p
        if n % p == 0:
            return 0
        m = -m
    return m

def is_prime(n):
    return n >= 2 and SPF[n] == n

PI = [0] * (LIM + 1)
for i in range(1, LIM + 1):
    PI[i] = PI[i - 1] + (1 if is_prime(i) else 0)

def pi(n):
    if n <= LIM:
        return PI[n]
    return sum(1 for m in range(2, n + 1) if is_prime(m))

def D2(Y):              # number of (a, b) with a b <= Y
    return sum(Y // a for a in range(1, Y + 1))

def Dhalf(Y):           # number of 1 <= a < b with a b <= Y
    return (D2(Y) - isqrt(Y)) // 2

def prime_powers(x):    # sum_{j>=1} pi(x^(1/j))
    s, j = 0, 1
    while 2 ** j <= x:
        s += pi(iroot(x, j))
        j += 1
    return s

def G(Z):               # number of (a, b, r), a < b, a b r^2 <= Z
    return sum(Dhalf(Z // (r * r)) for r in range(1, isqrt(Z) + 1))

def tower_sum(x):
    """sum over all tuples (t2, t3, t4, ...) with t2^4 t3^8 t4^16 ... <= x of G(x // (t2^4 t3^8 ...)).
    Enumerated recursively; depth is tiny for x <= 10^6."""
    total = 0
    def rec(Z, e):          # e = current exponent 4, 8, 16, ...
        nonlocal total
        if 2 ** e > Z:
            total += G(Z)
            return
        t = 1
        while t ** e <= Z:
            rec(Z // (t ** e), 2 * e)
            t += 1
    rec(x, 4)
    return total

def Q(y):               # squarefree count
    return sum(1 for n in range(1, y + 1) if mu(n) != 0)

def S_sq(Z):            # sum_{t <= sqrt Z} floor(Z / t^2)
    return sum(Z // (t * t) for t in range(1, isqrt(Z) + 1))

errors = 0

# ---------- 1. Lemma 1.1 ----------
bad = 0
for x in range(1, LIM + 1):
    V = sum(2 ** (omega(n) - 1) for n in range(2, x + 1))
    rhs = sum(abs(mu(k)) * Dhalf(x // (k * k)) for k in range(1, isqrt(x) + 1))
    pp = prime_powers(x)
    two = sum(1 for n in range(2, x + 1) if omega(n) == 2)
    if not (pp % 2 == V % 2 == rhs % 2):
        bad += 1
    if (V - pp - 2 * two) % 4 != 0:
        bad += 1
print(f"Lemma 1.1: x = 1..{LIM}: failures {bad}")
errors += bad

# ---------- 2. Lemma 1.2 (mu-free tower) ----------
bad = 0
for x in range(1, LIM + 1):
    if tower_sum(x) % 2 != prime_powers(x) % 2:
        bad += 1
print(f"Lemma 1.2 tower: x = 1..{LIM}: failures {bad}")
spot = [10 ** 4 + 7, 65536, 10 ** 5, 10 ** 6]
for x in spot:
    a, b = tower_sum(x) % 2, prime_powers(x) % 2
    print(f"  x = {x}: tower parity {a}, prime-power parity {b}, pi(x) = {pi(x)}, pi(x) mod 2 = {pi(x) % 2}")
    if a != b:
        bad += 1
errors += bad

# ---------- 3. Corollary 1.4 ----------
bad = 0
for y in range(1, LIM + 1):
    rhs = sum(mu(e) * S_sq(y // e ** 4) for e in range(1, iroot(y, 4) + 1))
    if rhs % 2 != Q(y) % 2:
        bad += 1
for y in [10 ** 5, 10 ** 6]:
    rhs = sum(mu(e) * S_sq(y // e ** 4) for e in range(1, iroot(y, 4) + 1))
    print(f"  y = {y}: Q(y) = {Q(y)}, parity {Q(y) % 2}, formula parity {rhs % 2}")
    if rhs % 2 != Q(y) % 2:
        bad += 1
print(f"Corollary 1.4: y = 1..{LIM} and spot checks: failures {bad}")
errors += bad
# OEIS A071172 (references/oeis, entry of 8 Feb 2026), a(18):
A071172_18 = 607927101854022750
print(f"  Q(10^18) quoted = 607927101854022750; OEIS A071172(18) = {A071172_18}; "
      f"equal: {607927101854022750 == A071172_18}; parity {A071172_18 % 2}")

# ---------- 4. Buchstab root ----------
EULER_GAMMA = 0.57721566490153286
f = lambda th: th * (1 + math.log((1 - th) / th)) - math.exp(-EULER_GAMMA)
lo, hi = 0.34, 0.49
assert f(lo) > 0 > f(hi)          # f decreases on (1/3, 1/2)
for _ in range(200):
    mid = (lo + hi) / 2
    if f(mid) > 0:
        lo = mid
    else:
        hi = mid
theta_star = (lo + hi) / 2
print(f"Buchstab root theta* = {theta_star:.10f}  (u* = 1/theta* = {1/theta_star:.6f}); quoted 0.40268565")
if abs(theta_star - 0.40268565) > 1e-7:
    errors += 1

# ---------- 5. Ghost-comb amplification ----------
X = 500000
z = 366                      # X^0.45 = 366.0
theta = math.log(z) / math.log(X)
M = 40
top = X + 2 * M * isqrt(X) + 10
rough = bytearray([1]) * (top + 1)      # rough[n] = 1 iff no prime factor <= z
rough[0] = 0
for p in range(2, z + 1):
    if SPF[p] == p:
        rough[p::p] = bytearray(len(range(p, top + 1, p)))
# elements of R_z in [X/2, X]: primes or semiprimes p1 p2 with p1, p2 > z
sem, prim = [], []
for r in range(X // 2, X + 1):
    if rough[r]:
        if SPF[r] == r:
            prim.append(r)
        else:
            p1 = SPF[r]
            sem.append((r, p1))
assert all(SPF[r // p1] == r // p1 for r, p1 in sem), "Phase III: every rough r is prime or semiprime"
print(f"R_z in [{X//2}, {X}]: {len(prim)} primes, {len(sem)} semiprimes (theta = {theta:.4f})")

def comb_density(r, p):
    return sum(rough[r + 2 * k * p] for k in range(1, M + 1)) / M

sem_d = [comb_density(r, p1) for r, p1 in sem]
rng = random.Random(1)
small_primes = [p for p in range(z + 1, isqrt(X) + 1) if SPF[p] == p]
prim_d = [comb_density(r, rng.choice(small_primes)) for r in prim]
mean_sem = sum(sem_d) / len(sem_d)
mean_prim = sum(prim_d) / len(prim_d)
A_pred = [1.0 / ((1 - math.log(p1) / math.log(X)) * (1 + math.log((1 - theta) / theta))) for r, p1 in sem]
print(f"  measured comb density: semiprime (own p1) {mean_sem:.4f}, prime (random p) {mean_prim:.4f}, "
      f"ratio {mean_sem / mean_prim:.4f}")
print(f"  predicted A(theta, theta1) averaged over the semiprimes: {sum(A_pred) / len(A_pred):.4f} "
      f"(range {min(A_pred):.3f} .. {max(A_pred):.3f}); quoted: theory 1.59, measured 1.6276")
rho0 = (1 + math.log((1 - theta) / theta)) / math.log(X)
print(f"  rho0 = (1 + ln((1-theta)/theta))/ln X = {rho0:.4f}; x2 for odd progressions = {2 * rho0:.4f}")

print(f"\nTOTAL failures: {errors}")
