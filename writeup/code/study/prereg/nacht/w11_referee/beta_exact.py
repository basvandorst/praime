import sys, itertools
from fractions import Fraction

def det(M):
    M = [[Fraction(v) for v in row] for row in M]
    n = len(M); s = Fraction(1)
    for c in range(n):
        p = next((r for r in range(c, n) if M[r][c] != 0), None)
        if p is None: return Fraction(0)
        if p != c: M[c], M[p] = M[p], M[c]; s = -s
        s *= M[c][c]
        for r in range(c + 1, n):
            f = M[r][c] / M[c][c]
            if f:
                for k in range(c, n): M[r][k] -= f * M[c][k]
    return s

def res(A, B):
    m, n = len(A) - 1, len(B) - 1
    S = []
    for i in range(n): S.append([0] * i + A[::-1] + [0] * (n - 1 - i))
    for i in range(m): S.append([0] * i + B[::-1] + [0] * (m - 1 - i))
    return det(S)

def interp(xs, ys):
    n = len(xs); coef = [Fraction(0)] * n
    for i in range(n):
        num = [Fraction(1)]; den = Fraction(1)
        for j in range(n):
            if j == i: continue
            num = [Fraction(0)] + num
            for k in range(len(num) - 1): num[k] -= xs[j] * num[k + 1]
            den *= xs[i] - xs[j]
        for k in range(n): coef[k] += ys[i] * num[k] / den
    return coef

def deg2(a): return a.bit_length() - 1
def pmod2(a, b):
    while a and deg2(a) >= deg2(b): a ^= b << (deg2(a) - deg2(b))
    return a
def pdiv2(a, b):
    q = 0
    while a and deg2(a) >= deg2(b):
        s = deg2(a) - deg2(b); q |= 1 << s; a ^= b << s
    return q, a
def gcd2(a, b):
    while b: a, b = b, pmod2(a, b)
    return a

def beta_of_L(Lbits):
    d = deg2(Lbits)
    L = [(Lbits >> i) & 1 for i in range(d + 1)]
    xs = list(range(2, 2 * d + 4)); dm = []; dp = []
    for a in xs:
        F = L[:]; F[0] -= a
        Fp = [i * F[i] for i in range(1, d + 1)]
        Fm = [F[i] * (-1) ** i for i in range(d + 1)]
        dm.append((-1) ** (d * (d - 1) // 2) * res(F, Fp))
        dp.append(res(F, Fm) / (2 ** d * F[0]))
    cm = interp(xs, dm); cp = interp(xs, dp)
    assert all(c.denominator == 1 for c in cm + cp)
    assert all(c == 0 for c in cm[d:]) and all(c == 0 for c in cp[d:])
    diff = [int(u - v) for u, v in zip(cm, cp)]
    assert all(c % 4 == 0 for c in diff)
    N = sum(((c // 4) & 1) << i for i, c in enumerate(diff))
    D = sum((int(c) & 1) << i for i, c in enumerate(cp))
    g = gcd2(N, D)
    return N // 1 if g == 0 else pdiv2(N, g)[0], pdiv2(D, g)[0]
