"""M(x) mod 4 by Theorem A (multiplicities {1:3, 2:2, 4:2, 8:2, ...}) in about x^(5/9) operations (M4.md).

Identity (Theorem A mod 4, RESEARCH.md section 1):
    M(x) == N(x) := #{(a, b, c, s1, s2, t1, t2, u1, u2, ...) : a b c (s1 s2)^2 (t1 t2)^4 (u1 u2)^8 ... <= x}  (mod 4).
Pairs:  N(x) = sum_g d(g) L_4(x // g^2),  L_k(Y) = sum_tau d(tau) L_2k(Y // tau^k),  base L_k(Y) = D_3(Y) when 2^k > Y.

The reduction (M4.md section 2): mod 4 only two kinds of pair products survive,
    d(g) ==  mu(r_j)  (mod 4)  if g = j^2, r_j the squarefree part of j;
    d(g) ==  2        (mod 4)  if g = p j^2 with p prime and v_p(j) even;
    d(g) ==  0        (mod 4)  otherwise,
so at every level
    L_k(Y) == sum_j mu(r_j) L_2k(Y // j^{2k})  +  2 * sum_{(j, p)} [L_2k(Y // (p j^2)^k) mod 2]   (mod 4),
and mod 2 the pair towers collapse to their diagonals (d(tau) odd iff tau is a square):
    L_2k(Z) mod 2 == sum_i L_4k(Z // i^{4k}) == ... == sum D_3(.) (mod 2),   D_3(W) mod 2 == sum_t Q(W // t^4) (mod 2),
with Q the squarefree count and Q mod 2 from parity.Q_parity (cost W^{1/4} log W).

Cost: the mu-weighted diagonal sums converge like zeta(20/9) zeta(40/9)..., so the exact part costs about 1.6 D_3(x)
= 1.6 x^{5/9} log x; the parity part is about pi(sqrt x) Q-parity calls, x^{1/2} with a small constant (M4.md).
The naive counter (nk_mult, all pairs enumerated) is also x^{5/9} but with the constant zeta(10/9)^2 ~ 92.

Usage:  python3 m4_swap.py check        validation against a Moebius sieve (x <= 10^6) and A084237
        python3 m4_swap.py cost K       ops and M(10^k) mod 4 for k = 8, 10, ..., K
        python3 m4_swap.py one X        M(X) mod 4"""
import sys, time, math
from math import isqrt
import numpy as np
from hull import Stat
from nk_mult import D3
from parity import Q_parity, tower_parity, iroot

# ---------- small tables ----------
def spf_table(n):
    spf = np.arange(n + 1)
    for i in range(2, isqrt(n) + 1):
        if spf[i] == i:
            sl = spf[i * i::i]
            mask = sl == np.arange(i * i, n + 1, i)
            sl[mask] = i
    return spf

def factor(n, spf):
    f = {}
    while n > 1:
        p = int(spf[n]); e = 0
        while n % p == 0: n //= p; e += 1
        f[p] = e
    return f

def primes_upto(n):
    s = np.ones(n + 1, dtype=np.bool_); s[:2] = False
    for i in range(2, isqrt(n) + 1):
        if s[i]: s[i * i::i] = False
    return np.nonzero(s)[0]

# ---------- parity of the pair towers ----------
def D3_parity(W):
    """D_3(W) mod 2 = #{n <= W : d_3(n) odd} = sum_t Q(W // t^4) mod 2."""
    s = 0; t = 1
    while t ** 4 <= W:
        s ^= Q_parity(W // t ** 4); t += 1
    return s

def L_parity(Z, e):
    """L_level(Z) mod 2 for the pair level whose diagonal exponent is e (= 2 * level): diagonals only."""
    if 2 ** (e // 2) > Z:
        return D3_parity(Z)
    s = 0; i = 1
    while i ** e <= Z:
        Stat.ops += 1
        s ^= L_parity(Z // i ** e, 2 * e); i += 1
    return s

# ---------- the mod-4 count ----------
class M4:
    def __init__(self, x):
        self.x = x
        self.spf = spf_table(max(iroot(x, 4), 10))
        self.primes = primes_upto(max(isqrt(x), 10))
        self.table_ops = isqrt(x)                 # the prime table, counted separately
        self.par_ops = 0; self.par_terms = 0      # cost of the weight-2 (parity) part

    def mu_r(self, j):
        """mu of the squarefree part of j, and the set of primes with odd exponent."""
        f = factor(j, self.spf)
        odd = {p for p, e in f.items() if e & 1}
        return (-1) ** len(odd), odd

    def L(self, Y, k):
        """L_k(Y) mod 4, pairs at exponent k (k = 2, 4, 8, ...)."""
        if 2 ** k > Y:
            return D3(Y) % 4
        tot = 0
        # squares g = j^2, weight mu(r_j)
        j = 1
        while j ** (2 * k) <= Y:
            Stat.ops += 1
            m, _ = self.mu_r(j)
            tot += m * self.L(Y // j ** (2 * k), 2 * k)
            j += 1
        # g = p j^2 with v_p(j) even, weight 2: parity of the rest
        par = 0
        j = 1
        ops0 = Stat.ops
        while j ** (2 * k) * 2 ** k <= Y:
            _, odd = self.mu_r(j)
            pmax = iroot(Y // j ** (2 * k), k)
            for p in self.primes[: np.searchsorted(self.primes, pmax, side="right")]:
                p = int(p)
                if p in odd: continue
                Stat.ops += 1; self.par_terms += 1
                par ^= L_parity(Y // (p * j * j) ** k, 4 * k)
            j += 1
        self.par_ops += Stat.ops - ops0
        return (tot + 2 * par) % 4

    def value(self):
        return self.L(self.x, 2)

def M4_value(x):
    return M4(x).value()

# ---------- validation ----------
def mertens_sieve(n):
    mu = np.ones(n + 1, dtype=np.int8); mu[0] = 0
    for p in primes_upto(isqrt(n) if n >= 4 else 2):
        p = int(p)
        mu[p::p] *= -1
        mu[p * p::p * p] = 0
    # the primes above sqrt(n) still need their sign
    isp = np.ones(n + 1, dtype=np.bool_); isp[:2] = False
    for p in primes_upto(isqrt(n) if n >= 4 else 2):
        isp[int(p) * int(p)::int(p)] = False
    big = np.nonzero(isp)[0]; big = big[big > isqrt(n)]
    for p in big:
        mu[p::p] *= -1
    return np.cumsum(mu.astype(np.int64))

A084237 = {}
try:
    for line in open("../../../data/study/parity/A084237.txt"):
        if line.startswith("#"): continue
        k, v = line.split(); A084237[int(k)] = int(v)
except FileNotFoundError:
    pass

if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else "check"
    if mode == "check":
        import random
        lim = 10 ** 6
        M = mertens_sieve(lim)
        rng = random.Random(7)
        xs = list(range(1, 301)) + [rng.randint(301, lim) for _ in range(40)] + [10 ** k for k in range(1, 7)]
        bad = 0
        for x in xs:
            v = M4_value(x)
            if v != int(M[x]) % 4:
                bad += 1; print("FAIL", x, v, int(M[x]) % 4)
        print(f"sieve check: {len(xs)} values, {bad} failures", flush=True)
        for k in range(7, 11):
            x = 10 ** k; v = M4_value(x)
            print(f"M(10^{k}) mod 4 = {v}  A084237: {A084237[k] % 4}  {'ok' if v == A084237[k] % 4 else 'FAIL'}", flush=True)
    elif mode == "one":
        x = int(sys.argv[2]); t = time.time(); Stat.ops = 0
        m = M4(x); v = m.value()
        print(f"M({x}) mod 4 = {v}  ops={Stat.ops:,} (+{m.table_ops:,} prime table)  time {time.time()-t:.1f}s")
    else:
        K = int(sys.argv[2]); prev = None
        for k in range(8, K + 1, 2):
            x = 10 ** k; t = time.time(); Stat.ops = 0
            m = M4(x); v = m.value(); ops = Stat.ops; dt = time.time() - t
            slope = "" if prev is None else f" slope {math.log10(ops / prev) / 2:.3f}"
            ref = A084237.get(k)
            agree = "" if ref is None else f" A084237 {ref % 4} {'ok' if ref % 4 == v else 'FAIL'}"
            print(f"10^{k}: M mod 4 = {v}  ops={ops:,} (+{m.table_ops:,} table) ops/x^(5/9)={ops / x ** (5 / 9):.2f} "
                  f"parity part {m.par_ops:,} ops in {m.par_terms:,} terms  {dt:.0f}s{slope}{agree}", flush=True)
            prev = ops
