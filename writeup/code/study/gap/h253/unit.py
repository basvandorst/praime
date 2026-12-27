"""Idea 30: the unit-cost arithmetic model.

Exact integers only. Counts arithmetic operations on unbounded integers (unit cost)
and tracks the bit length of the largest integer the construction ever holds.

Unit-cost convention, stated and enforced:
  each +, -, *, //, %, gcd, comparison on an arbitrarily large integer costs 1 operation.
  Powers 2^k are NOT free: pow2(k) is built by a repeated-squaring chain and every
  squaring/multiplication in that chain is counted.
"""
import math
from math import isqrt, gcd


class Machine:
    def __init__(self):
        self.ops = 0
        self.maxbits = 0

    def note(self, *vals):
        for v in vals:
            if v:
                b = int(v).bit_length()
                if b > self.maxbits:
                    self.maxbits = b

    def op(self, v=None):
        self.ops += 1
        if v is not None:
            self.note(v)
        return v

    # --- primitives -------------------------------------------------------
    def pow2(self, k):
        """2^k by repeated squaring; every multiplication counted."""
        r, base, e = 1, 2, k
        self.note(base)
        while e:
            if e & 1:
                r = self.op(r * base)
            e >>= 1
            if e:
                base = self.op(base * base)
        self.note(r)
        return r

    def powint(self, a, e):
        """a^e by repeated squaring; every multiplication counted."""
        r, base = 1, a
        self.note(a)
        while e:
            if e & 1:
                r = self.op(r * base)
            e >>= 1
            if e:
                base = self.op(base * base)
        return r

    # --- the construction -------------------------------------------------
    def binom(self, N, i):
        """C(N,i) by digit extraction from (1+2^k)^N, k = N+1."""
        k = N + 1
        B = self.pow2(k)                      # 2^k
        X = self.powint(self.op(B + 1), N)    # (1+B)^N   <- the big object
        self.note(X)
        shift = self.pow2(k * i)              # 2^(k*i)
        q = self.op(X // shift)               # floor(X / 2^(k*i))
        return self.op(q % B)                 # digit i in base B

    def fact(self, N):
        """N! by F(2m) = C(2m,m) F(m)^2, F(2m+1) = (2m+1) F(2m)."""
        if N <= 1:
            return 1
        if N & 1:
            return self.op(N * self.fact(N - 1))
        m = N >> 1
        Fm = self.fact(m)
        C = self.binom(N, m)
        sq = self.op(Fm * Fm)
        return self.op(C * sq)

    # --- primality and the gap -------------------------------------------
    def is_prime(self, n):
        """n prime  iff  gcd(n, floor(sqrt n)!) = 1."""
        if n < 2:
            return False
        M = isqrt(n)
        Q = self.fact(M)
        return self.op(gcd(n, Q)) == 1

    def next_gap(self, p, Gmax=400):
        for g in range(1, Gmax + 1):
            if self.is_prime(p + g):
                return g
        raise RuntimeError("no prime within Gmax")


def law_table(Ns):
    rows = []
    for N in Ns:
        M = Machine()
        F = M.fact(N)
        ok = (F == math.factorial(N))
        rows.append(dict(N=N, exact=ok, ops=M.ops, maxbits=M.maxbits,
                         ratio=M.maxbits / N**2 if N else 0.0,
                         opbound=60 * (math.log2(N))**2 + 200 if N > 1 else None))
    return rows


def fit(xs, ys):
    """least squares on logs, exact inputs, returns slope"""
    lx = [math.log(x) for x in xs]
    ly = [math.log(y) for y in ys]
    n = len(lx)
    mx, my = sum(lx) / n, sum(ly) / n
    num = sum((a - mx) * (b - my) for a, b in zip(lx, ly))
    den = sum((a - mx) ** 2 for a in lx)
    return num / den
