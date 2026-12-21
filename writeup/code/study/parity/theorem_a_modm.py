"""Theorem A for a general modulus m.

f multiplicative with f(p^e) == a_e (mod m) independent of p. In (Z/m)[[T]] write
    1 + sum_{e>=1} a_e T^e = prod_{k>=1} (1 - T^k)^{-m_k},   m_k in {0, ..., m-1},
(greedy: clear the lowest nonzero coefficient c at T^k by multiplying with (1 - T^k)^c).
Then
    sum_{n<=x} f(n) == N(x) = #{ (n_{k,i})_{k, i<=m_k} : prod_k prod_i n_{k,i}^k <= x }  (mod m),
because both sides are the summatory function of a multiplicative function with the same
local factor mod m (the right-hand side is the Dirichlet series prod_k zeta(k s)^{m_k}).
m = 2 is the Theorem A of README.md (then every m_k is 0 or 1).

Checks (brute force, x <= LIM): mu, |mu|, d_2, d_3, 2^omega, lambda, random a_e, for m in MODS.
Fast instance: M(x) mod 3 through m_k = 2 for k = 1, 3, 9, 27, ...:
    M(x) == sum_{P} tau(P) * D(x // P^3) over P with P^3 <= x, P = product of the 3-level pair, iterated  (mod 3)
(the 9-, 27-, ... levels nest the same way); D(y) is the hull-walk divisor sum of gcount.py, y^{1/3} time,
so the whole costs about x^{1/3} log^2 x.  `python3 theorem_a_modm.py check` runs the brute checks,
`python3 theorem_a_modm.py m3 K` computes M(10^k) mod 3 for k <= K against sieve values (k <= 8) and
the values of A084237 (data/study/parity/A084237.txt)."""
import random, sys, time
from math import isqrt, comb

E = 20

def mult_from_a(a, m):
    """Greedy multiplicities m_k, k = 1..E, in (Z/m)[[T]]."""
    a = [v % m for v in list(a) + [0] * (E + 1 - len(a))]
    assert a[0] == 1
    mult = {}
    for k in range(1, E + 1):
        c = a[k] % m
        if c:
            mult[k] = c
            for _ in range(c):                     # multiply by (1 - T^k)
                a = [(a[i] - (a[i - k] if i >= k else 0)) % m for i in range(E + 1)]
            assert a[k] == 0
    return mult

def a_from_mult(mult, m):
    """Coefficients of prod_k (1 - T^k)^{-m_k} mod m."""
    a = [1] + [0] * E
    for k, c in mult.items():
        for _ in range(c):                         # multiply by 1 + T^k + T^{2k} + ...
            for i in range(k, E + 1):
                a[i] = (a[i] + a[i - k]) % m
    return a

def rep_table(mult, lim):
    """rep[n] = number of tuples (n_{k,i}) with prod n_{k,i}^k = n, for n <= lim:
    the Dirichlet convolution of one k-th-power indicator per coordinate.  N(x) = sum_{n<=x} rep[n]."""
    rep = [0] * (lim + 1); rep[1] = 1
    for k, c in sorted(mult.items()):
        if 2 ** k > lim: break
        for _ in range(c):
            new = [0] * (lim + 1)
            j = 1
            while j ** k <= lim:
                jk = j ** k
                for n in range(1, lim // jk + 1):
                    if rep[n]: new[n * jk] += rep[n]
                j += 1
            rep = new
    return rep

def N_mult(x, mult):
    """Lattice count #{prod n_{k,i}^k <= x} (brute force through the representation table)."""
    return sum(rep_table(mult, x)[1:])

LIM = 20000
spf = list(range(LIM + 1))
for i in range(2, isqrt(LIM) + 1):
    if spf[i] == i:
        for j in range(i * i, LIM + 1, i):
            if spf[j] == j: spf[j] = i

def mult_sum_mod(a, x, m):
    """sum_{n<=x} f(n) mod m for the multiplicative f with f(p^e) = a_e."""
    tot = 0
    for n in range(1, x + 1):
        r, v = n, 1
        while r > 1 and v:
            p = spf[r]; e = 0
            while r % p == 0: r //= p; e += 1
            v = (v * a[e]) % m
        tot = (tot + v) % m
    return tot

def f_values(a, lim, m):
    """f(n) mod m for n <= lim, f multiplicative with f(p^e) = a_e."""
    f = [0] * (lim + 1); f[1] = 1 % m
    for n in range(2, lim + 1):
        p = spf[n]; r, e = n, 0
        while r % p == 0: r //= p; e += 1
        f[n] = (f[r] * a[e]) % m
    return f

def check(a, name, m, lim=LIM):
    """Pointwise: rep[n] == f(n) (mod m) for every n <= lim (hence every partial sum agrees)."""
    mult = mult_from_a(a, m)
    assert a_from_mult(mult, m) == [v % m for v in list(a) + [0] * (E + 1 - len(a))][:E + 1], (name, m, mult)
    rep = rep_table(mult, lim); f = f_values(a, lim, m)
    bad = sum(1 for n in range(1, lim + 1) if rep[n] % m != f[n])
    short = {k: c for k, c in mult.items() if k <= 12}
    print(f"m={m} {name:10s} mult(k<=12) = {short}  pointwise failures {bad}/{lim}")
    return bad

FUNCS = {
    "mu":      [1, -1] + [0] * (E - 1),
    "|mu|":    [1, 1] + [0] * (E - 1),
    "d_2":     [e + 1 for e in range(E + 1)],
    "d_3":     [comb(e + 2, 2) for e in range(E + 1)],
    "2^omega": [1] + [2] * E,
    "lambda":  [(-1) ** e for e in range(E + 1)],
}
MODS = [2, 3, 4, 5, 6, 8]

# ---- fast M(x) mod 3 ----------------------------------------------------------------
sys.path.insert(0, __import__("os").path.dirname(__file__) or ".")
from gcount import D, Stat

def icbrt(n):
    r = round(n ** (1 / 3))
    while r ** 3 > n: r -= 1
    while (r + 1) ** 3 <= n: r += 1
    return r

def tau_table(n):
    t = [0] * (n + 1)
    for d in range(1, n + 1):
        for j in range(d, n + 1, d): t[j] += 1
    return t

def M_mod3(x):
    """sum over levels k = 3, 9, 27, ... of pairs; each pair contributes tau(P) for its product P."""
    def level(rem, k):
        if 2 ** k > rem:
            return D(rem)
        lim = 1
        while (lim + 1) ** k <= rem: lim += 1
        t = tau_table(lim)
        tot = 0
        for P in range(1, lim + 1):
            tot += t[P] * level(rem // P ** k, 3 * k)
        return tot
    return level(x, 3) % 3

def M_sieve(n):
    mu = [1] * (n + 1); isp = [True] * (n + 1)
    for p in range(2, n + 1):
        if isp[p]:
            for j in range(p, n + 1, p):
                if j > p: isp[j] = False
                mu[j] = -mu[j]
            for j in range(p * p, n + 1, p * p): mu[j] = 0
    M = [0] * (n + 1)
    for i in range(1, n + 1): M[i] = M[i - 1] + mu[i]
    return M

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "check":
        rng = random.Random(11)
        total = 0
        for m in MODS:
            for name, a in FUNCS.items():
                total += check(a, name, m)
            for r in range(3):
                a = [1] + [rng.randrange(m) for _ in range(E)]
                total += check(a, f"random{r}", m)
        print("total pointwise failures", total)
    elif mode == "m3":
        K = int(sys.argv[2])
        M = M_sieve(10 ** min(K, 7))
        rng = random.Random(3)
        bad = 0
        for x in [rng.randint(1, 10 ** 6) for _ in range(30)] + [10 ** k for k in range(1, min(K, 7) + 1)]:
            r = M_mod3(x)
            if r != M[x] % 3: bad += 1
        print("random and 10^k checks against the sieve, failures:", bad)
        known = {}
        try:
            for line in open(__import__("os").path.join(__import__("os").path.dirname(__file__) or ".",
                                                        "../../../data/study/parity/A084237.txt")):
                p = line.split()
                if len(p) == 2 and p[0].isdigit(): known[int(p[0])] = int(p[1])
        except FileNotFoundError:
            pass
        print("k  M(10^k) mod 3  ops  ops/x^(1/3)  time  agrees")
        for k in range(1, K + 1):
            x = 10 ** k
            Stat.ops = 0; t0 = time.time()
            r = M_mod3(x)
            dt = time.time() - t0
            ref = known.get(k)
            agree = "" if ref is None else ("yes" if ref % 3 == r else "NO")
            print(f"{k:2d} {r} {Stat.ops:>14,d} {Stat.ops / x ** (1 / 3):10.1f} {dt:8.2f}s {agree}")
