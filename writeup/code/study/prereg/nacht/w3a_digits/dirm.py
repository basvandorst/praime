import cmath
from dirichlet import psi_seq, mobius

def pmod(a, b):
    db = b.bit_length()
    while a and a.bit_length() >= db:
        a ^= b << (a.bit_length() - db)
    return a

def pmulmod(a, b, m):
    r = 0
    while b:
        if b & 1: r ^= a
        b >>= 1; a <<= 1
        if a.bit_length() >= m.bit_length(): a ^= m
    return r

def factor_sqfree(M):
    fs = []; p = 2
    m = M
    d = 1
    while m.bit_length() > 1:
        for p in range(1 << d, 2 << d):
            if pmod(m, p) == 0 and all(pmod(p, q) for q in fs):
                is_irr = all(pmod(p, q) != 0 for q in range(2, 1 << (d // 2 + 1)))
                if is_irr:
                    fs.append(p)
                    while pmod(m, p) == 0:
                        q, r = divmod_poly(m, p); m = q
        d += 1
    return fs

def divmod_poly(a, b):
    q = 0; db = b.bit_length()
    while a and a.bit_length() >= db:
        s = a.bit_length() - db
        q ^= 1 << s; a ^= b << s
    return q, a

def dlog_table(P):
    d = P.bit_length() - 1; order = (1 << d) - 1
    if order == 1: return {1: 0}, 1
    for g in range(2, 1 << d):
        tab = {}; x = 1
        for e in range(order):
            if x in tab: break
            tab[x] = e; x = pmulmod(x, g, P)
        if len(tab) == order: return tab, order
    raise ValueError

class Modulus:
    def __init__(self, M):
        self.M = M; self.k = M.bit_length() - 1
        self.P = factor_sqfree(M)
        self.T = [dlog_table(p) for p in self.P]
        chars = [()]
        for tab, o in self.T: chars = [c + (x,) for c in chars for x in range(o)]
        self.chars = chars
    def key(self, f):
        out = []
        for p, (tab, o) in zip(self.P, self.T):
            r = pmod(f, p)
            if r == 0: return None
            out.append(tab[r])
        return tuple(out)
    def chi(self, c, key):
        s = sum(ci * ki / o for ci, ki, (tab, o) in zip(c, key, self.T))
        return cmath.exp(2j * cmath.pi * s)
    def class_counts(self, nlist):
        k = self.k; nmax = max(nlist)
        agg = [dict() for _ in range(k)]
        for d in range(k):
            for f in range(1 << d, 2 << d):
                kk = self.key(f)
                if kk is None: continue
                agg[d][kk] = agg[d].get(kk, 0) + 1
        idx = {c: i for i, c in enumerate(self.chars)}
        PSI = []
        for c in self.chars:
            if not any(c):
                PSI.append([0j] + [complex(2 ** n - sum(p.bit_length() - 1 for p in self.P if n % (p.bit_length() - 1) == 0)) for n in range(1, nmax + 1)])
                continue
            A = [sum(v * self.chi(c, kk) for kk, v in agg[d].items()) for d in range(k)]
            PSI.append(psi_seq(A, nmax))
        orders = [o for tab, o in self.T]
        memo = {}
        def pi(n, ci):
            if (n, ci) in memo: return memo[(n, ci)]
            c = self.chars[ci]; s = PSI[ci][n]
            for d in range(1, n):
                if n % d == 0:
                    cp = tuple((x * (n // d)) % o for x, o in zip(c, orders))
                    s -= d * pi(d, idx[cp])
            memo[(n, ci)] = s / n
            return memo[(n, ci)]
        res = {}
        units = [r for r in range(1 << k) if self.key(r) is not None]
        for n in nlist:
            pis = [pi(n, i) for i in range(len(self.chars))]
            cnt = {}
            for r in units:
                kk = self.key(r)
                cnt[r] = sum(self.chi(c, kk).conjugate() * pis[i] for i, c in enumerate(self.chars)) / len(self.chars)
            res[n] = cnt
        return res
