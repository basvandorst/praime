"""F_{2^r}[t] windows: per-element weights, PARI enumeration, Berlekamp-Massey over Q."""
import cypari2, sys, json
from fractions import Fraction
pari = cypari2.Pari()
pari.allocatemem(400_000_000)

def eta(a, _m={0: 1}):
    # eta(d) = sum_{t^2 | d} eta(t); on a prime power pi^a: eta(a) = sum_{b <= a/2} eta(b)
    if a not in _m:
        _m[a] = sum(eta(b) for b in range(a // 2 + 1))
    return _m[a]

def wY_factor(e):  # sum_{a <= e/2} eta(a) * tau(pi^(e-2a))
    return sum(eta(a) * (e - 2 * a + 1) for a in range(e // 2 + 1))

def wZ_factor(e):  # [e even] * sum_{a <= e/2} eta(a)
    return sum(eta(a) for a in range(e // 2 + 1)) if e % 2 == 0 else 0

def weights(exps):
    wy = wz = 1
    for e in exps:
        wy *= wY_factor(e); wz *= wZ_factor(e)
    return wy, wz

def window_stats(j, Gbits):
    """Over F_{2^j}: for every c, factor G + c; return N = sum(wY - wZ), PP = #prime powers, IRR = #irreducible,
    and the per-element identity check count."""
    g = pari(f"ffgen(2^{j}, 'g)")
    x = pari("'x")
    one = g ** 0
    G = sum((one * (x ** i) for i, b in enumerate(Gbits) if b), 0 * x)
    gp = [g ** i for i in range(j)]
    N = PP = IRR = bad = 0
    for c in range(2 ** j):
        e = 0 * g
        cc = c; i = 0
        while cc:
            if cc & 1:
                e = e + gp[i]
            cc >>= 1; i += 1
        f = G + e
        fa = pari.factor(f)
        exps = [int(v) for v in fa[1]]
        wy, wz = weights(exps)
        pp = 1 if len(exps) == 1 else 0
        if ((wy - wz) // 2) % 2 != pp:
            bad += 1
        N += wy - wz; PP += pp; IRR += 1 if exps == [1] else 0
    return N, PP, IRR, bad

def berlekamp_massey(seq):
    """Minimal LFSR over Q: returns connection polynomial coefficients C (C[0]=1) with
    sum_{i=0}^{L} C[i] s[n-i] = 0 for n >= L."""
    s = [Fraction(v) for v in seq]
    C = [Fraction(1)]; B = [Fraction(1)]; L = 0; m = 1; b = Fraction(1)
    for n in range(len(s)):
        d = s[n] + sum(C[i] * s[n - i] for i in range(1, L + 1))
        if d == 0:
            m += 1; continue
        T = C[:]
        coef = d / b
        C = C + [Fraction(0)] * (len(B) + m - len(C))
        for i in range(len(B)):
            C[i + m] -= coef * B[i]
        if 2 * L <= n:
            L = n + 1 - L; B = T; b = d; m = 1
        else:
            m += 1
    return C[:L + 1], L

def extend(seq, C, upto):
    s = [Fraction(v) for v in seq]
    L = len(C) - 1
    while len(s) < upto:
        n = len(s)
        s.append(-sum(C[i] * s[n - i] for i in range(1, L + 1)))
    return s

def bm_profile(seq):
    """Order of the minimal recurrence for every prefix length."""
    return [berlekamp_massey(seq[:t])[1] for t in range(1, len(seq) + 1)]
