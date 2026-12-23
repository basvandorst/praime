"""Explicit-formula check with a SMOOTH weight (the sharp cutoff at P makes the zero sum converge too slowly for a T = 60 truncation).
Weight w(p) = (1 - ln p / ln P) for p <= P (Cesaro / Riesz of order 1).  Then
  T_w(chi) = sum_{p <= P} chi(p) w(p) = -sum_rho I(rho) + (prime powers, small terms),   I(rho) = int_2^P t^{rho-1} w(t) / ln t dt,
and the zero sum converges like sum 1/gamma^2.  Prime-power term: sum_{p^j <= P, j >= 2} chi(p^j) w(p^j)/j is included on the actual side
(we compare Lambda-weighted sums over all prime powers, psi-style: sum_{n <= P} chi(n) Lambda(n) w(n) / ln n ... ) -- simpler: compare
   A(chi) = sum_{n <= P} chi(n) Lambda(n) w(n)          with            B(chi) = -sum_rho J(rho),  J(rho) = int_1^P t^{rho-1} w(t) dt  (exact closed form),
   plus the constant term from the pole of -L'/L at s = 0 / trivial zeros (small: O(1)); for primitive chi of conductor q, psi(x,chi) = -sum_rho x^rho/rho + O(log terms).
J(rho) with w(t) = 1 - ln t / ln P:  int_1^P t^{rho-1} dt - (1/ln P) int_1^P t^{rho-1} ln t dt = (P^rho - 1)/rho - (1/ln P)[P^rho ln P / rho - (P^rho - 1)/rho^2]
        = -1/rho + (P^rho - 1)/(rho^2 ln P).
Restricted to p = 1 mod 4 by averaging chi_k and chi_k chi_{-4}; conductors k = 1 mod 4 odd squarefree so both characters are primitive.
Output per k: A (actual, from primes and prime powers with Lambda and the weight), B (zeros, |gamma| <= T), and B's tail estimate.
"""
import sys, math, numpy as np, mpmath as mp
from sympy import primerange, factorint, jacobi_symbol
mp.mp.dps = 15
P = 49993; LP = math.log(P)
T = float(sys.argv[1]) if len(sys.argv) > 1 else 40.0
ks = [int(a) for a in sys.argv[2:]] or [5, 13, 17, 21, 29]

def chi_fun(k, twist4):
    def chi(n):
        if math.gcd(n, k) != 1: return 0
        v = jacobi_symbol(n, k)
        if twist4: v *= (0 if n % 2 == 0 else (1 if n % 4 == 1 else -1))
        return v
    return chi

def actual(k):
    # A = (1/2)[psi_w(chi_k) + psi_w(chi_k chi_-4)] over ALL prime powers n = p^j <= P (p = 2 and p = 3 mod 4 included: their even powers survive the average)
    tot = 0.0
    for p in primerange(2, P + 1):
        if k % p == 0: continue
        n = p
        while n <= P:
            c = jacobi_symbol(n, k)
            c4 = 0 if n % 2 == 0 else (1 if n % 4 == 1 else -1)
            tot += 0.5 * (c + c * c4) * math.log(p) * (1 - math.log(n) / LP); n *= p
    return tot

def zeros_of(tab, q):
    a = 0 if tab[(q - 1) % q] == 1 else 1
    chi = [mp.mpf(v) for v in tab]
    gauss = mp.fsum(chi[n] * mp.expjpi(2 * mp.mpf(n) / q) for n in range(q))
    eps = gauss / (mp.mpc(0, 1) ** a * mp.sqrt(q))
    def Z(t):
        s = mp.mpc(0.5, t)
        lam = (mp.mpf(q) / mp.pi) ** (s / 2) * mp.gamma((s + a) / 2) * mp.dirichlet(s, chi)
        return mp.re(lam / mp.sqrt(eps))
    step = 0.02; ts = np.arange(0.01, T, step); zs = []
    prev = Z(ts[0])
    for i in range(1, len(ts)):
        cur = Z(ts[i])
        if prev * cur < 0: zs.append(float(mp.findroot(Z, (ts[i - 1], ts[i]), solver='bisect', tol=1e-9)))
        prev = cur
    return zs, a

def J(gamma):
    rho = complex(0.5, gamma)
    return -1 / rho + (P ** rho - 1) / (rho * rho * LP)

print('P = %d, T = %.1f, weight w = 1 - ln n/ln P, Lambda-weighted sums restricted to p = 1 mod 4' % (P, T), flush=True)
for k in ks:
    if k % 4 != 1 or any(e > 1 for e in factorint(k).values()): continue
    A = actual(k)
    B = 0.0; nz = []
    for twist in (False, True):
        q = k * (4 if twist else 1)
        tab = [chi_fun(k, twist)(n) for n in range(q)]
        zs, a = zeros_of(tab, q); nz.append(len(zs))
        B += -sum(2 * J(g).real for g in zs) * 0.5
    # tail: zeros above T contribute ~ sqrt(P)/(gamma^2 ln P) each, density (1/2pi) ln(q gamma/2pi) -> integral
    tail = 0.5 * sum(math.sqrt(P) / LP * (1 / (2 * math.pi)) * math.log(k * (4 if tw else 1) * T / (2 * math.pi)) * 2 / T for tw in (False, True))
    print('k=%4d zeros %s  actual A = %9.2f   zeros B = %9.2f   diff = %8.2f   (tail scale ~ %.1f;  sqrt(P)=%.0f)' % (k, nz, A, B, A - B, tail, math.sqrt(P)), flush=True)
