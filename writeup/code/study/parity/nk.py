"""Fast N_K(x) = #{(n_k)_{k in K} : prod n_k^k <= x} for a set K of exponents, by convex hulls
on the two smallest exponents (k1 < k2) and enumeration of the rest.  Returns the exact count.

Cost law to test: ops ~ x^(1/(2 k1 + k2)) (times logs when the third exponent k3 <= 2 k1 + k2)."""
import sys, time
from math import isqrt
from hull import hull_count, Stat

def iroot(n, k):
    if n <= 0: return 0
    if k == 1: return n
    if k == 2: return isqrt(n)
    r = int(round(n ** (1.0 / k)))
    while r ** k > n: r -= 1
    while (r + 1) ** k <= n: r += 1
    return r

def curve(Y, k1, k2):
    """a as a function of b on a^k1 b^k2 = Y: fl, inside, steeper (exact integers)."""
    fl = lambda b: iroot(Y // b ** k2, k1)
    inside = lambda b, a: a ** k1 * b ** k2 <= Y
    steeper = lambda b, dx, dy: (k2 * dx) ** k1 * Y > (k1 * dy * b) ** k1 * b ** k2
    return fl, inside, steeper

C_DIRECT = 1.0

def C2(Y, k1, k2):
    """#{(a, b) >= 1 : a^k1 b^k2 <= Y}, k1 < k2."""
    if Y < 1: return 0
    if Y < 4000:
        fl = curve(Y, k1, k2)[0]
        return sum(fl(b) for b in range(1, iroot(Y, k2) + 1))
    # unit-slope point: k2 a = k1 b on the curve  ->  b_s = ((k2/k1)^k1 Y)^(1/(k1+k2))
    bs = int(((k2 / k1) ** k1 * Y) ** (1.0 / (k1 + k2)))
    bmax = iroot(Y, k2)
    if bs > bmax: bs = bmax
    fl, ins, st = curve(Y, k1, k2)
    b0 = int(C_DIRECT * Y ** (1.0 / (2 * k1 + k2))) + 1
    if b0 > bs: b0 = bs
    tot = 0
    for b in range(1, b0 + 1):
        tot += fl(b)
    Stat.ops += b0
    if bs > b0:
        tot += hull_count(b0 + 1, bs, fl, ins, st)
    # rows a with b > bs: a <= A := fl(bs + 1); count (g(a) - bs) with g(a) = floor((Y/a^k1)^(1/k2))
    if bs < bmax:
        A = fl(bs + 1)
        gl, gins, gst = curve(Y, k2, k1)        # b as a function of a
        a0 = int(C_DIRECT * Y ** (1.0 / (2 * k2 + k1))) + 1
        if a0 > A: a0 = A
        s = 0
        for a in range(1, a0 + 1):
            s += gl(a)
        Stat.ops += a0
        if A > a0:
            s += hull_count(a0 + 1, A, gl, gins, gst)
        tot += s - A * bs
    return tot

def N_K(x, K):
    K = sorted(K)
    ks = [k for k in K if 2 ** k <= x]
    if not ks: return 1
    if len(ks) == 1: return iroot(x, ks[0])
    k1, k2, rest = ks[0], ks[1], ks[2:]
    total = 0
    def rec(i, rem):
        nonlocal total
        if i == len(rest):
            total += C2(rem, k1, k2)
            return
        k = rest[i]; n = 1
        while n ** k <= rem:
            rec(i + 1, rem // n ** k)
            n += 1
    rec(0, x)
    return total

def N_K_direct(x, K):
    K = sorted(K)
    ks = [k for k in K if 2 ** k <= x]
    def rec(i, rem):
        if i == len(ks): return 1
        if i == len(ks) - 1: return iroot(rem, ks[i])
        k = ks[i]; tot = 0; n = 1
        while n ** k <= rem:
            tot += rec(i + 1, rem // n ** k); n += 1
        return tot
    return rec(0, x)

if __name__ == "__main__":
    import random
    rng = random.Random(3)
    bad = 0; tests = 0
    for _ in range(300):
        k1 = rng.randint(1, 4); k2 = rng.randint(k1 + 1, 6)
        Y = rng.randint(1, 10 ** 8)
        fl = curve(Y, k1, k2)[0]
        want = sum(fl(b) for b in range(1, iroot(Y, k2) + 1))
        got = C2(Y, k1, k2); tests += 1
        if got != want:
            bad += 1
            if bad < 5: print("C2 FAIL", Y, k1, k2, got, want)
    print(f"C2 random checks: {bad} failures in {tests}")
    bad = 0
    for K in ([1, 2], [1, 2, 4, 8, 16], [1, 3, 6, 12, 24], [1, 4], [2, 4], [1, 2, 4], [2, 3], [1, 4, 8], [2, 3, 5, 7]):
        for x in [10 ** 5, 10 ** 6 + 3, 10 ** 7, 5 * 10 ** 7, 10 ** 8]:
            if N_K(x, K) != N_K_direct(x, K): bad += 1; print("N_K FAIL", K, x)
    print(f"N_K checks against direct enumeration: {bad} failures")
    # cost law
    for K, theta in (([1, 2], 1 / 4), ([1, 3, 6, 12, 24, 48], 1 / 5), ([1, 4], 1 / 6), ([2, 3], 1 / 7), ([2, 4], 1 / 8), ([1, 2, 4], 1 / 4), ([1, 2, 4, 8, 16, 32, 64], 1 / 4)):
        prev = None; line = []
        for e in range(8, 21, 4):
            x = 10 ** e; Stat.ops = 0; t = time.time()
            v = N_K(x, K); ops = Stat.ops
            loc = "" if prev is None else f"{__import__('math').log10(ops / prev) / 4:.3f}"
            line.append(f"10^{e}: ops {ops} ({time.time()-t:.1f}s) slope {loc}")
            prev = ops
        print(f"K={K} predicted theta={theta:.4f} | " + " | ".join(line), flush=True)
