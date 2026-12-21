"""Theorem A check: for multiplicative f with f(p^e) == a_e (mod 2) independent of p,
sum_{n<=x} f(n) == N_K(x) (mod 2), N_K(x) = #{(n_k)_{k in K}: prod n_k^k <= x},
where sum a_e T^e = prod_{k in K} (1 - T^k)^{-1} in F_2[[T]].

Brute force: x <= 3000, random a_e and named functions (d_l, k-free, 2^omega, sigma-type)."""
import random, sys
from math import isqrt

E = 14                         # we need a_e for e <= log2(3000) < 12

def K_from_a(a):
    """Greedy: repeatedly clear the lowest nonzero coefficient e >= 1 by multiplying with (1 - T^e)."""
    a = list(a) + [0] * (E + 1 - len(a))
    a = [v & 1 for v in a]
    assert a[0] == 1
    K = []
    for e in range(1, E + 1):
        if a[e]:
            K.append(e)
            # multiply by (1 - T^e) == (1 + T^e): a <- a + T^e a
            a = [(a[i] ^ (a[i - e] if i >= e else 0)) for i in range(E + 1)]
            assert a[e] == 0
    return K

def a_from_K(K):
    """Coefficients of prod_{k in K} (1 - T^k)^{-1} mod 2 = partitions into parts from K, mod 2."""
    a = [1] + [0] * E
    for k in K:
        for i in range(k, E + 1):
            a[i] ^= a[i - k]
    return a

def N_K(x, K):
    """Brute force lattice count; coordinates with k > log2 x are forced to 1."""
    ks = [k for k in K if 2 ** k <= x]
    def rec(i, rem):
        if i == len(ks):
            return 1
        k = ks[i]; tot = 0; n = 1
        while n ** k <= rem:
            tot += rec(i + 1, rem // n ** k)
            n += 1
        return tot
    return rec(0, x)

LIM = 3000
spf = list(range(LIM + 1))
for i in range(2, isqrt(LIM) + 1):
    if spf[i] == i:
        for j in range(i * i, LIM + 1, i):
            if spf[j] == j: spf[j] = i

def mult_sum_parity(a, x):
    """sum_{n<=x} f(n) mod 2 for the multiplicative f with f(p^e) = a_e (0/1)."""
    tot = 0
    for n in range(1, x + 1):
        m, v = n, 1
        while m > 1 and v:
            p = spf[m]; e = 0
            while m % p == 0: m //= p; e += 1
            v &= a[e]
        tot ^= v
    return tot

def check(a, name, xs):
    K = K_from_a(a)
    assert a_from_K(K)[:len(a)] == [v & 1 for v in a][:E + 1][:len(a)], (name, K)
    bad = sum(1 for x in xs if mult_sum_parity(a, x) != N_K(x, K) % 2)
    print(f"{name:28s} K = {K}  failures {bad}/{len(xs)}")
    return bad

if __name__ == "__main__":
    rng = random.Random(7)
    xs = list(range(1, 300)) + [rng.randint(300, LIM) for _ in range(60)]
    total = 0
    from math import comb
    for l in range(2, 9):
        total += check([comb(e + l - 1, l - 1) % 2 for e in range(E + 1)], f"d_{l}", xs)
    for k in range(2, 6):
        total += check([1 if e < k else 0 for e in range(E + 1)], f"{k}-free", xs)
    total += check([1] + [0] * E, "1_{n=1}", xs)
    total += check([1] * (E + 1), "1 (all n)", xs)
    total += check([1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0, 0, 1, 1, 0], "d_3 pattern 1100", xs)
    for t in range(12):
        a = [1] + [rng.randint(0, 1) for _ in range(E)]
        total += check(a, f"random {''.join(map(str, a))}", xs)
    print("TOTAL failures", total)
