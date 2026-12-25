"""Second route to J(r): sum over the window of the number of monic degree-L divisors, via squarefree
decomposition + distinct-degree factorisation over F_{2^r} (pure Python, independent of lib11)."""
from lib11 import IRRED


class Field:
    def __init__(self, r):
        self.r = r; self.Q = 1 << r; self.mod = IRRED[r]

    def mul(self, a, b):
        res = 0; r = self.r; mod = self.mod
        while b:
            if b & 1: res ^= a
            b >>= 1; a <<= 1
            if a >> r: a ^= mod
        return res

    def inv(self, a):
        # a^(Q-2)
        e = self.Q - 2; res = 1; base = a
        while e:
            if e & 1: res = self.mul(res, base)
            base = self.mul(base, base); e >>= 1
        return res

    def sqrt(self, a):
        # a^(2^(r-1))
        for _ in range(self.r - 1):
            a = self.mul(a, a)
        return a


def trim(p):
    while len(p) > 1 and p[-1] == 0:
        p.pop()
    return p


def pmul(F, A, B):
    out = [0] * (len(A) + len(B) - 1)
    for i, a in enumerate(A):
        if a:
            for j, b in enumerate(B):
                if b:
                    out[i + j] ^= F.mul(a, b)
    return trim(out)


def pdivmod(F, A, B):
    A = list(A); B = trim(list(B))
    if len(B) == 1 and B[0] == 0:
        raise ZeroDivisionError
    dB = len(B) - 1; inv_lead = F.inv(B[-1])
    if len(A) - 1 < dB:
        return [0], trim(A)
    Qp = [0] * (len(A) - dB)
    for i in range(len(A) - 1, dB - 1, -1):
        if A[i]:
            t = F.mul(A[i], inv_lead); Qp[i - dB] = t
            for j in range(dB + 1):
                A[i - dB + j] ^= F.mul(t, B[j])
    return trim(Qp), trim(A[:dB] if dB > 0 else [0])


def pgcd(F, A, B):
    A = trim(list(A)); B = trim(list(B))
    while not (len(B) == 1 and B[0] == 0):
        _, R = pdivmod(F, A, B); A, B = B, R
    inv = F.inv(A[-1])
    return [F.mul(a, inv) for a in A]


def pderiv(F, A):
    # char 2: coefficient i*a_i = a_i if i odd else 0
    d = [A[i] if (i % 2 == 1) else 0 for i in range(1, len(A))]
    return trim(d) if d else [0]


def psqrt(F, A):
    # A has only even powers
    return trim([F.sqrt(A[i]) for i in range(0, len(A), 2)])


def is_one(A):
    return len(A) == 1 and A[0] == 1


def squarefree_decomp(F, g):
    """returns dict multiplicity -> squarefree monic factor (char 2, Geddes-Czapor-Labahn)."""
    out = {}
    def rec(g, mult):
        if is_one(g):
            return
        gp = pderiv(F, g)
        if len(gp) == 1 and gp[0] == 0:
            rec(psqrt(F, g), 2 * mult); return
        c = pgcd(F, g, gp); w, _ = pdivmod(F, g, c)
        i = 1
        while not is_one(w):
            y = pgcd(F, w, c); z, _ = pdivmod(F, w, y)
            if not is_one(z):
                out[i * mult] = pmul(F, out.get(i * mult, [1]), z)
            w = y; c, _ = pdivmod(F, c, y); i += 1
        if not is_one(c):
            rec(psqrt(F, c), 2 * mult)
    rec(g, 1)
    return out


def psq_mod(F, A, M):
    sq = [0] * (2 * len(A) - 1)
    for i, a in enumerate(A):
        sq[2 * i] = F.mul(a, a)
    _, R = pdivmod(F, sq, M)
    return R


def ddf(F, s):
    """distinct-degree factorisation of squarefree monic s: dict degree -> number of irreducible factors."""
    out = {}
    h = [0, 1]  # x
    d = 0
    while len(s) - 1 >= 2 * (d + 1):
        d += 1
        for _ in range(F.r):
            h = psq_mod(F, h, s)
        hx = list(h) + [0] * (2 - len(h)); hx[1] ^= 1; hx = trim(hx)
        if len(hx) == 1 and hx[0] == 0:
            gd = list(s)
        else:
            gd = pgcd(F, s, hx)
        if len(gd) > 1:
            out[d] = out.get(d, 0) + (len(gd) - 1) // d
            s, _ = pdivmod(F, s, gd)
            _, h = pdivmod(F, h, s)
    if len(s) > 1:
        dd = len(s) - 1
        out[dd] = out.get(dd, 0) + 1
    return out


def divisor_degree_poly(F, g, L):
    """number of monic divisors of g of degree exactly L."""
    sf = squarefree_decomp(F, g)
    poly = [1]
    for mult, s in sf.items():
        for d, cnt in ddf(F, s).items():
            fac = [0] * (mult * d + 1)
            for e in range(mult + 1):
                fac[e * d] = 1
            for _ in range(cnt):
                new = [0] * (len(poly) + len(fac) - 1)
                for i, a in enumerate(poly):
                    if a:
                        for j, b in enumerate(fac):
                            if b:
                                new[i + j] += a * b
                poly = new
    return poly[L] if L < len(poly) else 0


def J_window(G, L, k, r):
    import itertools
    F = Field(r)
    tot = 0
    for R in itertools.product(range(F.Q), repeat=k):
        g = list(G)
        for i in range(k):
            g[i] ^= R[i]
        tot += divisor_degree_poly(F, g, L)
    return tot
