"""GF(2^r) arithmetic (log tables), vectorised polynomial reduction, point counts J(r) of X_G,
and an exact (fraction) Berlekamp-Massey fit of the error sequence E(r) = J(r) - 2^(rk)."""
import numpy as np
from fractions import Fraction

IRRED = {1: 0b11, 2: 0b111, 3: 0b1011, 4: 0b10011, 5: 0b100101, 6: 0b1000011, 7: 0b10000011,
         8: 0b100011011, 9: 0b1000010001, 10: 0b10000001001, 11: 0b100000000101, 12: 0b1000001010011, 13: 0b10000000011011, 14: 0b100000000101011, 15: 0b1000000000000011, 16: 0b10000000000101011}


def gf_tables(r):
    """exp/log tables of GF(2^r) for a primitive element (search one)."""
    Q = 1 << r
    mod = IRRED[r]

    def mulx(a, g):  # a * g by shift-and-reduce (scalar)
        res = 0
        while g:
            if g & 1:
                res ^= a
            g >>= 1
            a <<= 1
            if a & Q:
                a ^= mod
        return res
    for g in range(2, Q):
        exp = [1]
        x = 1
        ok = True
        for i in range(1, Q - 1):
            x = mulx(x, g)
            if x == 1:
                ok = False
                break
            exp.append(x)
        if ok and len(exp) == Q - 1:
            exp = np.array(exp + exp, dtype=np.int64)  # doubled for index wrap
            log = np.zeros(Q, dtype=np.int64)
            log[exp[:Q - 1]] = np.arange(Q - 1)
            return exp, log
    if r == 1:
        return np.array([1, 1], dtype=np.int64), np.array([0, 0], dtype=np.int64)
    raise RuntimeError("no primitive element found")


class GF:
    def __init__(self, r):
        self.r = r
        self.Q = 1 << r
        self.exp, self.log = gf_tables(r)

    def mul(self, a, b):
        """vectorised product of arrays a, b (int64 in [0, Q))."""
        a = np.asarray(a, dtype=np.int64)
        b = np.asarray(b, dtype=np.int64)
        if self.r == 1:
            return a & b
        out = self.exp[self.log[a] + self.log[b]]
        return np.where((a == 0) | (b == 0), 0, out)


def all_monic(F, L):
    """array (Q^L, L) of coefficient vectors c_0..c_{L-1} of all monic degree-L polynomials over F."""
    Q = F.Q
    N = Q ** L
    idx = np.arange(N, dtype=np.int64)
    cols = []
    for j in range(L):
        cols.append((idx // Q ** j) % Q)
    return np.stack(cols, axis=1) if L > 0 else np.zeros((1, 0), dtype=np.int64)


def count_small_remainders(F, G, L, k):
    """#{C monic of degree L over F : deg(G mod C) < k}. G: list of F_2 coefficients, G[i] coeff of x^i, monic deg n."""
    n = len(G) - 1
    C = all_monic(F, L)  # (N, L): C = x^L + sum c_j x^j
    N = C.shape[0]
    cur = [np.full(N, int(G[i]), dtype=np.int64) for i in range(n + 1)]
    for i in range(n, L - 1, -1):
        t = cur[i]
        if not t.any():
            continue
        # x^i = x^(i-L) * x^L = -x^(i-L) * (sum c_j x^j)  (char 2: minus = plus)
        for j in range(L):
            cur[i - L + j] ^= F.mul(t, C[:, j])
        cur[i] = np.zeros(N, dtype=np.int64)
    ok = np.ones(N, dtype=bool)
    for i in range(k, L):
        ok &= (cur[i] == 0)
    return int(ok.sum())


def J_sequence(G, L, k, rmax, budget=1 << 22):
    """J(r) for r = 1..rmax with Q^L <= budget."""
    out = []
    for r in range(1, rmax + 1):
        if (1 << (r * L)) > budget:
            break
        F = GF(r)
        out.append(count_small_remainders(F, G, L, k))
    return out


def berlekamp_massey(seq):
    """minimal LFSR over Q for the sequence; returns connection polynomial coefficients c (c[0]=1):
    sum_{i} c[i] s[t-i] = 0 for t >= L."""
    seq = [Fraction(s) for s in seq]
    C = [Fraction(1)]
    B = [Fraction(1)]
    L = 0
    m = 1
    b = Fraction(1)
    for t in range(len(seq)):
        d = seq[t]
        for i in range(1, L + 1):
            d += C[i] * seq[t - i]
        if d == 0:
            m += 1
            continue
        T = C[:]
        coef = d / b
        C = C + [Fraction(0)] * (len(B) + m - len(C))
        for i in range(len(B)):
            C[i + m] -= coef * B[i]
        if 2 * L <= t:
            L = t + 1 - L
            B = T
            b = d
            m = 1
        else:
            m += 1
    return C[:L + 1], L


def eigenvalues_from_connection(C):
    """roots of the characteristic polynomial x^L + c1 x^(L-1) + ... + cL."""
    coeffs = [float(c) for c in C]
    if len(coeffs) <= 1:
        return np.array([])
    return np.roots(coeffs)
