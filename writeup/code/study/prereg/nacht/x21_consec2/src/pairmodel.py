import sys, math, json
from math import gcd, log

def primes_upto(n):
    s = bytearray([1]) * (n + 1)
    s[0] = s[1] = 0
    for i in range(2, int(n ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, n + 1, i)))
    return [i for i in range(n + 1) if s[i]]

PR = primes_upto(2_000_000)

def s0_array(q, z, hmax):
    use = [p for p in PR if q % p and (z is None or p <= z)]
    base = 1.0
    for p in use:
        base *= p * (p - 2) / (p - 1) ** 2 if p > 2 else 0.0
    two_in = 2 in use
    if two_in:
        base_odd = 1.0
        for p in use:
            if p > 2:
                base_odd *= p * (p - 2) / (p - 1) ** 2
    small = [p for p in use if p <= hmax]
    out = [0.0] * (hmax + 1)
    for h in range(1, hmax + 1):
        if two_in:
            if h % 2:
                out[h] = -1.0
                continue
            v = 2 * base_odd
            for p in small:
                if p > 2 and h % p == 0:
                    v *= (p - 1) / (p - 2)
        else:
            v = base
            for p in small:
                if h % p == 0:
                    v *= (p - 1) / (p - 2)
        out[h] = v - 1.0
    return out

def fractions(q, z, Ls):
    hmax = int(45 * max(Ls)) + 10
    S0 = s0_array(q, z, hmax)
    phi = sum(1 for a in range(q) if gcd(a, q) == 1)
    units = [a for a in range(q) if gcd(a, q) == 1]
    CS = [[0.0] * (hmax + 1) for _ in range(q)]
    for s in range(q):
        acc = 0.0
        for x in range(1, hmax + 1):
            if x % q == s:
                acc += S0[x]
            CS[s][x] = acc
    res = {L: {} for L in Ls}
    for a in units:
        good = [r for r in range(q) if gcd(r + a, q) == 1]
        u = [1 if gcd(t + a, q) == 1 else 0 for t in range(hmax + 1)]
        N = [0] * (hmax + 1)
        P1 = [0.0] * (hmax + 1)
        P2 = [0.0] * (hmax + 1)
        P3 = [0.0] * (hmax + 1)
        for h in range(2, hmax + 1):
            N[h] = N[h - 1] + u[h - 1]
            P1[h] = P1[h - 1] + (S0[h - 1] if u[h - 1] else 0.0)
        for h in range(1, hmax + 1):
            P2[h] = sum(CS[(h - r) % q][h - 1] for r in good) if h > 1 else 0.0
        for h in range(2, hmax + 1):
            P3[h] = P3[h - 1] + (P2[h - 1] if u[h - 1] else 0.0)
        for L in Ls:
            c = q / (phi * L)
            al = 1 - c
            k = c / al
            tot = {}
            for h in range(1, hmax + 1):
                b = (a + h) % q
                if gcd(b, q) != 1:
                    continue
                term = (al ** N[h]) * ((1 + S0[h]) - k * (P1[h] + P2[h]) + k * k * P3[h])
                tot[b] = tot.get(b, 0.0) + term
            for b, v in tot.items():
                res[L][(a, b)] = v
    return res

if __name__ == "__main__":
    zarg = sys.argv[1]
    z = None if zarg == "inf" else int(zarg)
    Ls = [float(x) for x in open(sys.argv[2]).read().split()]
    out = {}
    for q in [3, 4, 5, 7, 8]:
        r = fractions(q, z, Ls)
        out[str(q)] = {f"{L:.6f}": {f"{a},{b}": v for (a, b), v in t.items()} for L, t in r.items()}
    json.dump(out, open(sys.argv[3], "w"))
